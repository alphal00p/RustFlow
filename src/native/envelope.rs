//! A boundd closure: one Laporta system over a fixed seed envelope instead
//! of the RHS closure of the level loop (opt-in, [`EnvelopeOptions`]).
//!
//! The level loop reduces its targets by searching every integral on the
//! right-hand side of a rule it found, level by level. On five-loop families
//! that closure reaches 10^5 integrals although the targets reduce onto a few
//! dozen: D2302's main graph searches 84,528 integrals (83,632 rules) to
//! reduce six targets onto 32 leaves.
//!
//! Here the seeds are fixed in advance: every nonzero subsector of the
//! targets' sectors, with dots and numerator rank a fixed amount above the
//! targets' own. The system is eliminated modulo a 61-bit prime at a fixed
//! pseudo-random point of every parameter, harder integrals first in the
//! order of the sector solvers (including their bubble permutations). The
//! pivots that the targets reach through pivot tails, whatever the values,
//! and every pivot used in forming those rows, are then eliminated again
//! exactly, over rational functions of the parameters, in the same order.
//! Each exact pivot must have the modular lead and evaluate to the modular
//! row at the point; any difference declines the envelope and the closure
//! runs as before.
//!
//! The exact pivots become ordinary rules, which strictly descend in the
//! solvers' order. Their leaves with a nonzero coefficient form the level
//! loop's first frontier, so every leaf is still searched by the existing
//! machinery, which reduces it further or keeps it as a master; a leaf whose
//! coefficient vanishes only at the modular point is found by the loop's own
//! support checks or by the replays. No result is ever assembled from the
//! envelope alone.
//!
//! A nonzero leaf outside the box (a row of a seed reached it, in any
//! sector), or one in a target's own sector on a face of the box above the
//! targets, shows that the box is too small; with `widenings` the box then
//! grows by one dot or one rank, as the leaves require, and is solved again.
//! Without, when the widenings are spent, or when the next box would exceed
//! `max_equations`, such leaves are searched by the level loop like any
//! other, and the stage message says how many there were.
//!
//! With `masters`, the final box is solved once more with one more dot, and
//! a leaf inside that box that was a leaf of the smaller box as well is kept
//! as a master without the level loop's sector search; the rules come from
//! the larger box.
//!
//! With `per_sector`, every sector has its own bounds on dots and rank. A box
//! is widened only in the sectors of the leaves that lie outside it or on a
//! nonzero face of it (in any sector) and their subsectors, the `masters`
//! check adds a dot only in the leaves' sectors and their subsectors, and
//! every later box is solved incrementally: only the rows of its new seeds
//! are eliminated, on top of the pivots of the box before ([`IncrementalEnvelope`]).
//!
//! # Elimination
//!
//! Pivots live in one arena ([`PivotTable`], 12 bytes per entry). A row is
//! reduced in a sparse accumulator ([`Accumulator`]): dense values with a
//! three-level bitset of the touched columns, so that subtracting a pivot
//! costs its own length, and the row is written back sorted once. Rows are
//! described first by (lead, length, seed, template), sorted, and only one
//! window of them is instantiated at a time. The formation of a pivot (the
//! pivots its row was reduced by) is not stored: the exact replay recomputes
//! it for the pivots it needs by reducing the row again against the final
//! table up to its own lead, which meets the same pivots in the same order
//! because pivots are written once. The replay then forms each exact pivot
//! as soon as the pivots its formation uses are formed ([`replay_counted`]: no depth
//! barrier; the longest remaining chain of work first), and frees every exact
//! helper row after its last use. It eliminates over rational functions with
//! factorized denominators ([`form_exact`]) and gives the structural pivots
//! back as canonical rational functions.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering as Atomic};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use rustred::algebra::{Coefficient, CoefficientPolynomial};
use rustred::solver::{Integral as NativeIntegral, IntegralOrder, SourceSystem};
use symbolica::domains::rational_polynomial::FromNumeratorAndDenominator;
use symbolica::prelude::*;

use super::coefficient::{Coefficient as Exact, CoefficientField as ExactField};
use super::parametric::memo::{RawBatch, RawRule};
use crate::Result;
use crate::reduction::EnvelopeOptions;

mod reconstruct;

const P: u64 = (1 << 61) - 1;

fn reduce_wide(z: u128) -> u64 {
    let lo = (z as u64) & P;
    let hi = (z >> 61) as u64;
    let s = lo + (hi & P) + (hi >> 61);
    let s = (s & P) + (s >> 61);
    if s >= P { s - P } else { s }
}
fn mul(a: u64, b: u64) -> u64 {
    reduce_wide(a as u128 * b as u128)
}
fn add(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P { s - P } else { s }
}
fn sub(a: u64, b: u64) -> u64 {
    if a >= b { a - b } else { a + P - b }
}
fn pow(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(r, a);
        }
        a = mul(a, a);
        e >>= 1;
    }
    r
}
fn inv(a: u64) -> u64 {
    pow(a, P - 2)
}
fn signed(v: i64) -> u64 {
    if v >= 0 {
        (v as u64) % P
    } else {
        P - ((-v) as u64 % P)
    }
}
fn integer_mod(value: &Integer) -> u64 {
    if let Integer::Single(n) = value {
        return signed(*n);
    }
    let text = value.to_string();
    let (negative, digits) = text
        .strip_prefix('-')
        .map_or((false, text.as_str()), |rest| (true, rest));
    let mut out = 0u64;
    for digit in digits.bytes() {
        out = add(mul(out, 10), u64::from(digit - b'0'));
    }
    if negative && out != 0 { P - out } else { out }
}

struct Monomial {
    coefficient: u64,
    exponents: Vec<(usize, u16)>,
}

/// One source row term: shifts of the seed's indices (or fixed indices) and
/// its coefficient polynomial in the parameters and the seed's indices.
struct Template<const N: usize> {
    offsets: [i16; N],
    fixed: [Option<i16>; N],
    monomials: Vec<Monomial>,
}

fn templates<const N: usize>(sources: &SourceSystem<N>) -> Vec<Vec<Template<N>>> {
    sources
        .rows()
        .iter()
        .map(|row| {
            row.iter()
                .map(|term| {
                    let powers = term.integral.powers();
                    let mut offsets = [0i16; N];
                    let mut fixed = [None; N];
                    for axis in 0..N {
                        if powers[axis].is_symbolic() {
                            offsets[axis] = powers[axis].value();
                        } else {
                            fixed[axis] = Some(powers[axis].value());
                        }
                    }
                    let monomials = (&term.coefficient)
                        .into_iter()
                        .map(|m| Monomial {
                            coefficient: integer_mod(m.coefficient),
                            exponents: m
                                .exponents
                                .iter()
                                .enumerate()
                                .filter(|(_, e)| **e > 0)
                                .map(|(v, e)| (v, *e))
                                .collect(),
                        })
                        .collect();
                    Template {
                        offsets,
                        fixed,
                        monomials,
                    }
                })
                .collect()
        })
        .collect()
}

/// Lines, dots and numerator rank of a concrete integral.
fn weight<const N: usize>(powers: &[i16; N]) -> (usize, usize, usize) {
    let lines = powers.iter().filter(|&&n| n > 0).count();
    let dots = powers.iter().filter(|&&n| n > 0).map(|&n| (n - 1) as usize).sum();
    let rank = powers.iter().filter(|&&n| n < 0).map(|&n| (-n) as usize).sum();
    (lines, dots, rank)
}

/// The leaves `leaves` by (lines, dots, rank) ([`weight`]), most first, for
/// a stage line: `; outside by (lines, dots, rank): (7, 1, 0) x 40, ...`.
fn weight_histogram<const N: usize>(leaves: &[[i16; N]]) -> String {
    if leaves.is_empty() {
        return String::new();
    }
    let mut counts: BTreeMap<(usize, usize, usize), usize> = BTreeMap::new();
    for leaf in leaves {
        *counts.entry(weight(leaf)).or_default() += 1;
    }
    let mut counts: Vec<((usize, usize, usize), usize)> = counts.into_iter().collect();
    counts.sort_by_key(|&(w, n)| (std::cmp::Reverse(n), w));
    let parts: Vec<String> = counts.iter().map(|((l, d, r), n)| format!("({l}, {d}, {r}) x {n}")).collect();
    format!("; outside by (lines, dots, rank): {}", parts.join(", "))
}

fn binomial(n: usize, k: usize) -> u128 {
    (0..k).fold(1u128, |acc, i| acc * (n - i) as u128 / (i + 1) as u128)
}

/// Every nonzero subsector of the targets' sectors.
pub(super) fn sectors<const N: usize>(targets: &[[i16; N]], zero: &[[bool; N]]) -> Vec<[bool; N]> {
    let zero: HashSet<&[bool; N]> = zero.iter().collect();
    let mut tops: Vec<[bool; N]> = targets.iter().map(|t| t.map(|n| n > 0)).collect();
    tops.sort_unstable();
    tops.dedup();
    let contains = |big: &[bool; N], small: &[bool; N]| (0..N).all(|a| !small[a] || big[a]);
    let maximal: Vec<[bool; N]> = tops
        .iter()
        .filter(|s| !tops.iter().any(|t| t != *s && contains(t, s)))
        .copied()
        .collect();
    let mut out = HashSet::new();
    for top in &maximal {
        let lines: Vec<usize> = (0..N).filter(|&a| top[a]).collect();
        for bits in 0u64..(1 << lines.len()) {
            let mut sector = [false; N];
            for (i, &a) in lines.iter().enumerate() {
                sector[a] = bits & (1 << i) != 0;
            }
            if !zero.contains(&sector) {
                out.insert(sector);
            }
        }
    }
    let mut out: Vec<[bool; N]> = out.into_iter().collect();
    out.sort_unstable();
    out
}

/// The bounds of one box: at most `.0` dots on the lines of each sector and
/// at most `.1` numerator powers on its other slots, by sector.
type Budgets = Vec<(usize, usize)>;

/// Seeds of one box, sector by sector; with `previous` (a box inside this
/// one) only the seeds it does not hold.
fn seeds<const N: usize>(
    sectors: &[[bool; N]],
    budgets: &[(usize, usize)],
    previous: Option<&[Option<(usize, usize)>]>,
    seeded: &[bool],
) -> Vec<[i16; N]> {
    fn compositions(slots: usize, total: usize, out: &mut Vec<Vec<u8>>) {
        fn go(slot: usize, left: usize, current: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
            if slot == current.len() {
                out.push(current.clone());
                return;
            }
            for k in 0..=left {
                current[slot] = k as u8;
                go(slot + 1, left - k, current, out);
            }
            current[slot] = 0;
        }
        let mut current = vec![0u8; slots];
        go(0, total, &mut current, out);
    }
    let mut seeds = Vec::new();
    for (index, sector) in sectors.iter().enumerate() {
        // A symmetry-routed sector has no seeds of its own.
        if !seeded[index] {
            continue;
        }
        let (dots, rank) = budgets[index];
        let on: Vec<usize> = (0..N).filter(|&a| sector[a]).collect();
        let off: Vec<usize> = (0..N).filter(|&a| !sector[a]).collect();
        let (mut d, mut r) = (Vec::new(), Vec::new());
        compositions(on.len(), dots, &mut d);
        compositions(off.len(), rank, &mut r);
        for d in &d {
            let total_dots: usize = d.iter().map(|&k| usize::from(k)).sum();
            for r in &r {
                if let Some(Some((old_dots, old_rank))) = previous.map(|p| p[index]) {
                    let total_rank: usize = r.iter().map(|&k| usize::from(k)).sum();
                    if total_dots <= old_dots && total_rank <= old_rank {
                        continue;
                    }
                }
                let mut powers = [0i16; N];
                for (i, &a) in on.iter().enumerate() {
                    powers[a] = 1 + i16::from(d[i]);
                }
                for (i, &a) in off.iter().enumerate() {
                    powers[a] = -i16::from(r[i]);
                }
                seeds.push(powers);
            }
        }
    }
    seeds
}

fn sector_seed_count<const N: usize>(sector: &[bool; N], dots: usize, rank: usize) -> u128 {
    let lines = sector.iter().filter(|&&a| a).count();
    binomial(lines + dots, dots).saturating_mul(binomial(N - lines + rank, rank))
}

fn seed_count<const N: usize>(sectors: &[[bool; N]], budgets: &[(usize, usize)], seeded: &[bool]) -> u128 {
    sectors
        .iter()
        .zip(budgets)
        .zip(seeded)
        .filter(|(_, seeded)| **seeded)
        .map(|((s, &(dots, rank)), _)| sector_seed_count(s, dots, rank))
        .fold(0u128, u128::saturating_add)
}

/// Exact number of seeds inside `rect` that lie outside `previous`, for
/// `seeded` sectors.
fn new_seed_count<const N: usize>(
    sectors: &[[bool; N]],
    rect: &[(usize, usize)],
    previous: &[(usize, usize)],
    seeded: &[bool],
) -> u128 {
    sectors
        .iter()
        .enumerate()
        .filter(|&(i, _)| seeded[i])
        .map(|(i, s)| {
            let (rd, rr) = rect[i];
            let (pd, pr) = previous[i];
            let total = sector_seed_count(s, rd, rr);
            let overlap = sector_seed_count(s, rd.min(pd), rr.min(pr));
            total.saturating_sub(overlap)
        })
        .fold(0u128, u128::saturating_add)
}

/// Build the `rank = 1` check rectangles for scalar (`rank == 0`) leaves of a
/// pure-scalar box (no sector has numerator seeds: every `budgets[i].1 ==
/// 0`), capping the checked dots at `max_dots` and propagating through
/// symmetry `routes`. A box with a numerator bound anywhere gets none
/// (Review D5 M-1): its rank-1 rows reach the subsectors that hold rank-1
/// integrals inside the box, where a new rank-1 leaf would not be told
/// apart from one the box holds anyway. No such box ran a rank-1 check in
/// the cold five-loop Wave 7 (every check was on a rank-0 box); in Wave 5
/// about 1% did, all of them boxes the leaking D4b check had widened.
fn rank1_check_rectangles<const N: usize>(
    sectors: &[[bool; N]],
    budgets: &[(usize, usize)],
    index_of: &HashMap<[bool; N], usize>,
    seeded: &[bool],
    routes: Option<&Routes<N>>,
    leaf_powers: &[[i16; N]],
    max_dots: usize,
) -> (Budgets, HashSet<usize>) {
    let mut rects = budgets.to_vec();
    let mut grown = HashSet::new();
    if budgets.iter().any(|b| b.1 > 0) {
        return (rects, grown);
    }
    for p in leaf_powers {
        let sector = p.map(|n| n > 0);
        let idx = index_of[&sector];
        if !seeded[idx] {
            continue;
        }
        let (_, dots, rank) = weight(p);
        let (d, r) = budgets[idx];
        if dots > d || rank != 0 || r != 0 {
            continue;
        }
        let check_dots = dots.min(max_dots);
        for (index, sub) in sectors.iter().enumerate() {
            if (0..N).all(|a| !sub[a] || sector[a]) && budgets[index].1 == 0 {
                if grown.insert(index) {
                    rects[index] = (check_dots, 1);
                } else {
                    rects[index] = (rects[index].0.max(check_dots), 1);
                }
            }
        }
    }
    if let Some(routes) = routes {
        loop {
            let mut changed = false;
            for index in 0..sectors.len() {
                let Some(rep) = routes.representative.get(&sectors[index]) else {
                    continue;
                };
                if !grown.contains(&index) {
                    continue;
                }
                let bound = rects[index];
                for (other, sub) in sectors.iter().enumerate() {
                    if !(0..N).all(|a| !sub[a] || rep[a]) || budgets[other].1 > 0 {
                        continue;
                    }
                    let next = if grown.insert(other) {
                        bound
                    } else {
                        (rects[other].0.max(bound.0), 1)
                    };
                    if next != rects[other] {
                        rects[other] = next;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    (rects, grown)
}

/// The leaves of the rank-1 check's copy that make its reduction not taken
/// (D5b; Review D5 M-1): every leaf the dot check does not reach (`known`)
/// that lies outside the box (`beyond`), in a routed sector (`routed`: no
/// route, which the level loop searches) or above the targets' largest
/// numerator rank `max_rank`. A dotted scalar reduced onto an unreduced
/// rank-1 integral is a change of basis, not a reduction, and would bring
/// that integral and its derivatives to every later box.
fn rank1_escapes<const N: usize>(
    leaves: &[[i16; N]],
    known: &HashSet<[i16; N]>,
    beyond: impl Fn(&[i16; N]) -> bool,
    routed: impl Fn(&[i16; N]) -> bool,
    max_rank: usize,
) -> Vec<[i16; N]> {
    leaves
        .iter()
        .filter(|p| !known.contains(*p) && (beyond(p) || routed(p) || weight(p).2 > max_rank))
        .copied()
        .collect()
}

/// The leaves that make the `masters` check's rank-first elimination (E1)
/// not taken: those the dot check does not reach (`known`) that would not be
/// kept as masters without a sector search (`settled`: inside the box, off
/// its faces, in a seeded sector, and not reduced by the check). Taking such
/// a leaf would send a new integral to a sector search, which reduces in the
/// solvers' order: a dotted scalar there goes to a rank-1 integral below it,
/// which comes back as a master with its derivatives (on the five-loop
/// `D1688`, eight dotted scalars the dot check keeps went to 17 scalar leaves,
/// four on the box's face, and the next round's boxes to rank 3 and 1.6 M
/// equations).
fn rank_first_escapes<const N: usize>(
    leaves: &[[i16; N]],
    known: &HashSet<[i16; N]>,
    settled: impl Fn(&[i16; N]) -> bool,
) -> Vec<[i16; N]> {
    leaves.iter().filter(|p| !known.contains(*p) && !settled(p)).copied().collect()
}

/// Whether the leaf `p` would be kept as a master without a sector search
/// ([`reduce`]'s `interior`, and the rank-1 check's acceptance through
/// [`rank_first_escapes`]): in a seeded sector (`routed` false: a leaf of a
/// routed sector has no route, and the level loop searches it), inside its
/// sector's bounds `bound` (dots, rank), off the box's dots face
/// (`dots == bound.0 > 0`) and rank face (`rank == bound.1 > 0`), whose own
/// rows reach outside the box, and, when `checked` is given (a `masters`
/// check), a leaf before the check's own seeds. Review E1 M2 tests each
/// clause.
fn settled<const N: usize>(p: &[i16; N], bound: (usize, usize), routed: bool, checked: Option<&HashSet<[i16; N]>>) -> bool {
    let (_, dots, rank) = weight(p);
    let (d, r) = bound;
    !routed
        && dots <= d
        && rank <= r
        && !(d > 0 && dots == d)
        && !(r > 0 && rank == r)
        && checked.is_none_or(|leaves| leaves.contains(p))
}

/// The integrals of `like`'s sector with `dots` dots and `like`'s numerator
/// powers on the other axes (the test faults' made-up leaves).
#[cfg_attr(not(test), allow(dead_code))]
fn dot_layer<const N: usize>(like: &[i16; N], dots: usize) -> Vec<[i16; N]> {
    fn go<const N: usize>(axis: usize, left: usize, current: &mut [i16; N], out: &mut Vec<[i16; N]>) {
        if axis == N {
            if left == 0 {
                out.push(*current);
            }
            return;
        }
        if current[axis] <= 0 {
            go(axis + 1, left, current, out);
            return;
        }
        for extra in 0..=left {
            current[axis] = 1 + extra as i16;
            go(axis + 1, left - extra, current, out);
        }
        current[axis] = 1;
    }
    let mut current = like.map(|n| if n > 0 { 1 } else { n });
    let mut out = Vec::new();
    go(0, dots, &mut current, &mut out);
    out
}

/// The `per_sector` `masters` check's rank-1 seeds eliminated on a copy of
/// the box (D5b) or with the box's seeds in the rank-first order (E1), with
/// the governor's reservation for that state, held for as long as it lives
/// (through its formation and exact replay, Review D5 L-1).
struct Rank1Check<const N: usize> {
    state: IncrementalEnvelope<N>,
    /// A rank-first state's marks: where its box's seeds end, and where its
    /// rank-1 seeds end (before the check's dot seeds), to which it is
    /// rolled back to be kept beside the box (Review E3 M2, L2).
    marks: Option<(Mark, Mark)>,
    _reservation: Option<crate::governor::Reservation>,
}

/// The reservation of a rank-1 check's state that lives on (Review E1 L2)
/// at its measured `bytes`: the one taken at its estimate, resized, or one
/// taken now when the estimate was below [`crate::governor::LARGE_BUILD`]
/// (none taken) and the state grew past it.
fn govern_measured(
    govern: Govern<'_>,
    reservation: Option<crate::governor::Reservation>,
    bytes: usize,
) -> Result<Option<crate::governor::Reservation>> {
    match reservation {
        Some(mut reservation) => {
            reservation.resize(bytes);
            Ok(Some(reservation))
        }
        None => govern(bytes),
    }
}

/// How the `masters` check eliminates its rank-1 seeds (E1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Rank1Order {
    /// On a copy of the box in the solvers' order only (D5b).
    Standard,
    /// On a copy of the box in the solvers' order first; when that copy is
    /// not taken, again in the rank-first order.
    Fallback,
    /// In the rank-first order only ([`IncrementalEnvelope::rank_first`]):
    /// every rule the check emits is scalar.
    RankFirst,
}

#[cfg(test)]
thread_local! {
    pub(crate) static RANK1_ORDER: std::cell::Cell<Option<Rank1Order>> = const { std::cell::Cell::new(None) };
    /// Test record of the envelope rules this thread emitted (cleared by the
    /// tests): each rule's target, the integrals of its right-hand side, and
    /// whether every one of them is strictly easier than the target in the
    /// solvers' order.
    #[allow(clippy::type_complexity)]
    pub(crate) static RULES: std::cell::RefCell<Vec<(Vec<i16>, Vec<Vec<i16>>, bool)>> = const { std::cell::RefCell::new(Vec::new()) };
    /// Test record of the rank-first states this thread formed rules from:
    /// how many, the sums of their [`IncrementalEnvelope::rank_first_audit`],
    /// and their route rows (Review E1 M3).
    pub(crate) static RANK_FIRST_AUDIT: std::cell::Cell<[usize; 5]> = const { std::cell::Cell::new([0; 5]) };
}

/// The rank-1 check's order, from the diagnostic switch
/// `RUSTFLOW_ENVELOPE_RANK1`: `rank-first` (the default, also when the
/// variable is unset or empty), `fallback` or `standard` (D5b), for
/// comparisons. Any other value is an error, never a silent default (Review
/// E1 L4).
fn rank1_order() -> Result<Rank1Order> {
    #[cfg(test)]
    if let Some(order) = RANK1_ORDER.get() {
        return Ok(order);
    }
    parse_rank1_order(std::env::var("RUSTFLOW_ENVELOPE_RANK1"))
}

fn parse_rank1_order(value: std::result::Result<String, std::env::VarError>) -> Result<Rank1Order> {
    let invalid = |value: &dyn std::fmt::Debug| {
        crate::Error::InvalidInput(format!(
            "RUSTFLOW_ENVELOPE_RANK1={value:?}: expected rank-first (the default), fallback or standard"
        ))
    };
    match value {
        Err(std::env::VarError::NotPresent) => Ok(Rank1Order::RankFirst),
        Err(std::env::VarError::NotUnicode(raw)) => Err(invalid(&raw)),
        Ok(value) => match value.trim() {
            "" | "rank-first" => Ok(Rank1Order::RankFirst),
            "fallback" => Ok(Rank1Order::Fallback),
            "standard" => Ok(Rank1Order::Standard),
            _ => Err(invalid(&value)),
        },
    }
}

/// The stage-cache identity fragment of a rank-1 order other than the
/// default (Review E1 L4): such an order reduces a `per_sector` `masters`
/// box differently, so its stages are kept apart. `None` for the default,
/// whose keys stay as they were; an invalid value is keyed as given (the
/// envelope then fails with [`rank1_order`]'s error).
pub(super) fn rank1_order_key() -> Option<String> {
    match rank1_order() {
        Ok(Rank1Order::RankFirst) => None,
        Ok(order) => Some(format!("rank1={order:?}")),
        Err(_) => Some(format!("rank1-raw={:?}", std::env::var_os("RUSTFLOW_ENVELOPE_RANK1"))),
    }
}

/// A step at which the test switch [`RANK1_FAULT`] makes the rank-1 check's
/// copy decline (Review D5 L-2), as a coincidence of the modular point or
/// the routes would, or gives the rank-first elimination (E1) a leaf the dot
/// check does not reach that a sector search would take, as the five-loop
/// `D1688`'s boxes do and the small families of the tests do not: one beyond
/// the box (`Escape`), on its dots face (`EscapeFace`), inside it but no
/// leaf before the check (`EscapeUnchecked`), or in a routed sector
/// (`EscapeRouted`, a symmetry-routed box). `Checked` drops a leaf of the
/// rank-first state that was a leaf before its dot seeds from the dot
/// check's own record (as when the two orders' leaves before the check
/// differ), so that only the rank-first check's record keeps it a master.
/// `ExactPriced` declines the copy's exact replay on its price (E9a, Fix F),
/// as an estimate over its limit and a replay over its budget would, as a
/// box of no formation work (so that the dot check's box, of at least as
/// many leaves, would decline alike); `ExactPricedHeavy` as a box of more
/// formation work than any (so that the dot check's box stands).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) enum Rank1Fault {
    Extend,
    Formation,
    Exact,
    ExactPriced,
    ExactPricedHeavy,
    Escape,
    EscapeFace,
    EscapeUnchecked,
    EscapeRouted,
    Checked,
}

#[cfg(test)]
thread_local! {
    pub(crate) static RANK1_FAULT: std::cell::Cell<Option<Rank1Fault>> = const { std::cell::Cell::new(None) };
}

/// Whether the test switch [`RANK1_FAULT`] makes the copy decline at `step`.
#[cfg(test)]
fn rank1_fault(step: Rank1Fault) -> bool {
    RANK1_FAULT.get() == Some(step)
}

#[cfg(not(test))]
fn rank1_fault(_: Rank1Fault) -> bool {
    false
}

#[cfg(test)]
thread_local! {
    /// Test switch: the `per_sector` extension of a [`reduce`] call (0 for
    /// its first box) that declines once made, as one whose routes outgrow
    /// `max_routes` does (Review E2a L1).
    pub(crate) static EXTEND_FAULT: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// Whether the test switch [`EXTEND_FAULT`] makes extension `round` decline.
#[cfg(test)]
fn extend_fault(round: usize) -> bool {
    EXTEND_FAULT.get() == Some(round)
}

#[cfg(not(test))]
fn extend_fault(_: usize) -> bool {
    false
}

#[cfg(test)]
thread_local! {
    /// Test switch: the `per_sector` leaf rectangles ([`leaf_rectangles`])
    /// of a [`reduce`] call are judged no better than the box, as when they
    /// leave as many leaves outside it or on its face, and are undone.
    pub(crate) static LEAF_RECTANGLES_UNTAKEN: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Test switch: the extension of a box by its rank outliers' rectangles
    /// ([`reduce_outliers`]) declines once its rows are eliminated, as one
    /// whose exact replay would not fit in memory does.
    pub(crate) static OUTLIER_FAULT: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Test switch: the leaves of a box's rank outliers' rules outside it
    /// or on its face are not settled inside it ([`settle_outlier_leaves`])
    /// and go to the level loop, as before.
    pub(crate) static OUTLIER_LEAVES_UNSETTLED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Test record: the seeds of `per_sector` boxes on this thread left out
    /// because the state they extend holds them already.
    pub(crate) static HELD_SEEDS_SKIPPED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Test switch: leaves added to the goal of the outliers' settlement
    /// ([`settle_outlier_leaves`]) on this thread, as if the outliers'
    /// rules reached them outside the box or on its face.
    pub(crate) static OUTLIER_GOAL_EXTRA: std::cell::RefCell<Vec<Vec<i16>>> = const { std::cell::RefCell::new(Vec::new()) };
    /// Test switch: leaves added to a box's leaves and interior (presumed
    /// masters) on this thread before its outliers' settlement
    /// ([`settle_outlier_leaves`]), as if the box had kept them unreduced.
    pub(crate) static BOX_LEAF_EXTRA: std::cell::RefCell<Vec<Vec<i16>>> = const { std::cell::RefCell::new(Vec::new()) };
    /// Test record of the last outliers' settlement on this thread
    /// ([`settle_outlier_leaves`]): the rules' targets it merged, the box's
    /// leaves that are pivots of its extended state, the leaves not the
    /// box's its rectangles checked, and the box's interior (presumed
    /// masters) and leaves after it, each sorted.
    #[allow(clippy::type_complexity)]
    pub(crate) static SETTLED: std::cell::RefCell<Option<[Vec<Vec<i16>>; 5]>> = const { std::cell::RefCell::new(None) };
    /// Test switch: the equation bound of the outliers' settlement
    /// ([`settle_outlier_leaves`]) on this thread, in place of
    /// `max_equations` (the box's and the outliers' extension's stay).
    pub(crate) static TEST_SETTLE_EQUATIONS: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// The equation bound of the outliers' settlement: `max_equations`, or the
/// tests' [`TEST_SETTLE_EQUATIONS`] on this thread.
fn settle_equations(max_equations: usize) -> usize {
    #[cfg(test)]
    if let Some(bound) = TEST_SETTLE_EQUATIONS.get() {
        return bound;
    }
    max_equations
}

#[cfg(test)]
fn leaf_rectangles_untaken() -> bool {
    LEAF_RECTANGLES_UNTAKEN.get()
}

#[cfg(test)]
fn outlier_leaves_unsettled() -> bool {
    OUTLIER_LEAVES_UNSETTLED.get()
}

#[cfg(not(test))]
fn outlier_leaves_unsettled() -> bool {
    false
}

#[cfg(not(test))]
fn leaf_rectangles_untaken() -> bool {
    false
}


#[cfg(test)]
fn outlier_fault() -> bool {
    OUTLIER_FAULT.get()
}

#[cfg(not(test))]
fn outlier_fault() -> bool {
    false
}

/// Where the test switch [`UNTAKEN`] makes the `per_sector` masters check
/// not taken, as when it leaves more leaves outside its box than the box
/// before it (`D2603::part0`), which no small family of the tests does:
/// always (`Check`), or only when the dot check is judged alone, after a
/// taken rank-1 check declined in its formation or exact replay
/// (`DotCheckAlone`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) enum Untaken {
    Check,
    DotCheckAlone,
}

#[cfg(test)]
thread_local! {
    pub(crate) static UNTAKEN: std::cell::Cell<Option<Untaken>> = const { std::cell::Cell::new(None) };
}

/// Whether the `per_sector` masters check is not taken: its leaves lie
/// outside its box `outside` times, more than the `before` leaves of the box
/// before it outside that box (`alone`: the dot check judged alone).
fn untaken(outside: usize, before: usize, alone: bool) -> bool {
    #[cfg(test)]
    match UNTAKEN.get() {
        Some(Untaken::Check) => return true,
        Some(Untaken::DotCheckAlone) if alone => return true,
        _ => {}
    }
    let _ = alone;
    outside > before
}

// ---------------------------------------------------------------------------
// Symmetry routes.

/// The `template` of a row that is a verified symmetry route rather than a
/// source row; its `seed` indexes [`IncrementalEnvelope::routes`].
const ROUTE: u16 = u16::MAX;

/// Verified exact symmetry routes for a symmetry-routed box (`per_sector`
/// with symmetry rules, see [`EnvelopeOptions::per_sector`]).
///
/// A routed sector has a census representative, another sector of its class,
/// and seeds no IBP rows of its own. Every integral `k` of a routed sector
/// that a row reaches (or a target) gets the row `k - T(k)` of its exact
/// transport `k = T(k)` instead, when every term of `T(k)` lies strictly
/// below `k` in the order of `k`'s sector, outside the zero sectors in the
/// box's sectors, and has a coefficient with a constant denominator (no
/// guard); its new terms are routed in turn, which ends as the order is well
/// founded. An integral without such a route is left without a row: it is a
/// leaf the level loop searches, and never kept as a master.
pub(super) struct Routes<'a, const N: usize> {
    /// Every routed sector, with its representative.
    pub representative: HashMap<[bool; N], [bool; N]>,
    /// The exact transport `k = sum c_j k_j` of `k` with every `k_j`
    /// strictly below `k` in the given order (that of `k`'s sector), or none.
    #[allow(clippy::type_complexity)]
    pub route: &'a (dyn Fn(&[i16; N], &IntegralOrder<N>) -> Option<Vec<([i16; N], Coefficient)>> + Sync),
    /// Names the routes (bank and routed sectors) in kept-box keys.
    pub identity: [u8; 32],
}

/// One symmetry route row at the modular point: `(k, 1)` first, then
/// `(k_j, -c_j)`.
#[derive(Clone)]
struct RouteRow<const N: usize> {
    terms: Vec<([i16; N], u64)>,
}

impl<const N: usize> RouteRow<N> {
    /// The routed integral `k`.
    fn key(&self) -> [i16; N] {
        self.terms[0].0
    }
}

/// The sectors of a symmetry-routed box: the downward closed `sectors` with
/// the representative of every routed sector among them and all its nonzero
/// subsectors, closed again (a representative's subsectors may be routed).
/// Without routes, `sectors` sorted.
pub(super) fn routed_sectors<const N: usize>(
    sectors: &[[bool; N]],
    zero: &[[bool; N]],
    representative: &HashMap<[bool; N], [bool; N]>,
) -> Vec<[bool; N]> {
    let zero: HashSet<&[bool; N]> = zero.iter().collect();
    let mut out: BTreeSet<[bool; N]> = sectors.iter().copied().collect();
    let mut stack: Vec<[bool; N]> = out.iter().copied().collect();
    while let Some(sector) = stack.pop() {
        let Some(rep) = representative.get(&sector) else { continue };
        let lines: Vec<usize> = (0..N).filter(|&a| rep[a]).collect();
        for bits in 0u64..(1 << lines.len()) {
            let mut sub = [false; N];
            for (i, &a) in lines.iter().enumerate() {
                sub[a] = bits & (1 << i) != 0;
            }
            if !zero.contains(&sub) && out.insert(sub) {
                stack.push(sub);
            }
        }
    }
    out.into_iter().collect()
}

/// The bounds of a `per_sector` box widened for `leaves` (outside its box
/// or on its faces): only the sectors of these leaves and their subsectors
/// grow, each as far as its leaves need, the leaf one dot (rank) inside. A
/// sector's rows reach its subsectors with as many dots and as much rank as
/// its own seeds; a subsector left behind holds integrals no seed of its own
/// reduces, and the exact replay of such a box runs through long formations.
///
/// With `routes`, the box is the one that will be eliminated
/// ([`propagate`]): a grown routed sector raises its representative, which
/// need not lie below the leaf's sector. Counted without them (E2a), the
/// capped `D0434::part0` box was widened at 2,574,125 equations and came to
/// 3,568,250 once routed, above `max_equations`, which declined the whole
/// envelope.
fn widened_by_leaves<'a, const N: usize>(
    sectors: &[[bool; N]],
    budgets: &Budgets,
    index_of: &HashMap<[bool; N], usize>,
    leaves: impl Iterator<Item = &'a [i16; N]>,
    routes: Option<&Routes<'_, N>>,
) -> Budgets {
    let mut next = budgets.clone();
    for p in leaves {
        let (_, dots, rank) = weight(p);
        let leaf = p.map(|n| n > 0);
        let (mut d, mut r) = budgets[index_of[&leaf]];
        if dots > d || (d > 0 && dots == d) {
            d = d.max(dots + 1);
        }
        if rank > r || (r > 0 && rank == r) {
            r = r.max(rank + 1);
        }
        for (index, sector) in sectors.iter().enumerate() {
            if (0..N).all(|a| !sector[a] || leaf[a]) {
                next[index] = (next[index].0.max(d), next[index].1.max(r));
            }
        }
    }
    if let Some(routes) = routes {
        propagate(sectors, &mut next, &routes.representative);
    }
    next
}

/// The L-shaped widening of a `per_sector` box for `leaves` outside it or on
/// its faces (E5b, E6.4a): a rectangle of each leaf's own in its sector and
/// their subsectors, seeded beside the box (extra seeds, as the `masters`
/// check's) without raising its bounds. On an axis where the leaf lies
/// outside its sector's bounds or on their face, the rectangle reaches one
/// dot (rank) beyond the leaf, as [`widened_by_leaves`] grows the box; on
/// the other axis it stays at the leaf's own value, instead of the sector's
/// whole bound. [`widened_by_leaves`] grows every sector below a leaf to the
/// leaf's dots at the sector's full rank: on `D2603::part0` its 72 outside
/// leaves, every one with one dot and rank 0 or 1 in sectors of rank bound
/// 3, need 9,238,175 equations that way. E5b's rectangles went one rank
/// above the leaf as well (79,618 new seeds, 2,244,175 equations, 1,417 s to
/// eliminate); at the leaf's own rank they take 15,030 new seeds and 629,475
/// equations, and settle the same leaves (Diag E6: 137 s, 72 -> 5 leaves).
/// Leaves of one sector share its rectangle, the most of each axis; a
/// routed sector's rectangle goes to its representative and the
/// representative's subsectors, as its bounds do ([`propagate`]). Returns
/// the rectangle by sector, `None` where none grows.
fn leaf_rectangles<'a, const N: usize>(
    sectors: &[[bool; N]],
    budgets: &Budgets,
    index_of: &HashMap<[bool; N], usize>,
    leaves: impl Iterator<Item = &'a [i16; N]>,
    routes: Option<&Routes<'_, N>>,
) -> Vec<Option<(usize, usize)>> {
    // Grow `rectangle` to hold `need`; whether it changed.
    fn grow(rectangle: &mut Option<(usize, usize)>, need: (usize, usize)) -> bool {
        let next = match *rectangle {
            Some((d, r)) => (d.max(need.0), r.max(need.1)),
            None => need,
        };
        std::mem::replace(rectangle, Some(next)) != Some(next)
    }
    let mut rectangles: Vec<Option<(usize, usize)>> = vec![None; sectors.len()];
    for p in leaves {
        let (_, dots, rank) = weight(p);
        let leaf = p.map(|n| n > 0);
        let (d, r) = budgets[index_of[&leaf]];
        let need_dots = if dots > d || (d > 0 && dots == d) { dots + 1 } else { dots };
        let need_rank = if rank > r || (r > 0 && rank == r) { rank + 1 } else { rank };
        for (index, sector) in sectors.iter().enumerate() {
            if (0..N).all(|a| !sector[a] || leaf[a]) {
                grow(&mut rectangles[index], (need_dots, need_rank));
            }
        }
    }
    if let Some(routes) = routes {
        loop {
            let mut changed = false;
            for index in 0..sectors.len() {
                let (Some(rep), Some(bound)) = (routes.representative.get(&sectors[index]), rectangles[index]) else {
                    continue;
                };
                for (other, sector) in sectors.iter().enumerate() {
                    if (0..N).all(|a| !sector[a] || rep[a]) {
                        changed |= grow(&mut rectangles[other], bound);
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    rectangles
}

/// Raise the representative of every routed sector, and its subsectors, to
/// the routed sector's bounds, to a fixed point: a route carries a routed
/// integral's dots and rank (at most) into its representative's sector and
/// the subsectors that pinched lines leave.
fn propagate<const N: usize>(
    sectors: &[[bool; N]],
    budgets: &mut Budgets,
    representative: &HashMap<[bool; N], [bool; N]>,
) {
    loop {
        let mut changed = false;
        for index in 0..sectors.len() {
            let Some(rep) = representative.get(&sectors[index]) else { continue };
            let bound = budgets[index];
            for (other, sector) in sectors.iter().enumerate() {
                if (0..N).all(|a| !sector[a] || rep[a]) {
                    let grown = (budgets[other].0.max(bound.0), budgets[other].1.max(bound.1));
                    if grown != budgets[other] {
                        budgets[other] = grown;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            return;
        }
    }
}

/// Sort `row` by column, sum equal columns and drop zeros.
fn normalize(row: &mut Vec<(u32, u64)>) {
    row.sort_unstable_by_key(|e| e.0);
    let mut w = 0usize;
    for r in 0..row.len() {
        if w > 0 && row[w - 1].0 == row[r].0 {
            row[w - 1].1 = add(row[w - 1].1, row[r].1);
        } else {
            row[w] = row[r];
            w += 1;
        }
    }
    row.truncate(w);
    row.retain(|e| e.1 != 0);
}

/// The envelope's outcome.
pub(super) enum Outcome<const N: usize> {
    /// Exact rules for the reached pivots, their factored nonconstant
    /// denominator guards (each rule's `rule_guards[i]` indexes into
    /// `guard_bases`), and the leaves the targets reduce onto with a nonzero
    /// coefficient at the modular point.
    Reduced {
        batch: RawBatch<N>,
        guard_bases: Vec<CoefficientPolynomial>,
        rule_guards: Vec<Vec<u32>>,
        leaves: Vec<[i16; N]>,
        /// The leaves strictly inside the box: no row of theirs leaves it.
        interior: Vec<[i16; N]>,
        /// The targets left to the level loop as rank outliers
        /// ([`rank_outliers`]), without a rule: their sectors keep their
        /// parametric search (Review E2a M3).
        left: Vec<[i16; N]>,
        summary: String,
    },
    /// The closure must reduce the targets; the reason names the limit.
    Declined(String),
}

/// Boxes with at least this many rows are eliminated in parallel windows.
const PARALLEL_ROWS: usize = 50_000;
/// Rows instantiated and eliminated together. On D2302's 2,057,880-row box,
/// 32,768 rows take 18.4 s on 16 threads against 26.6 s with 8,192, at 10 MB
/// more peak memory.
const PARALLEL_WINDOW: usize = 32_768;
/// Eliminations of at least this many new rows report their row setup
/// (route rows included) before they start.
const ROUTE_NOTE_ROWS: usize = 100_000;
/// Rows a round's ordered pass may reduce itself before the rest go to a
/// parallel round.
const PARALLEL_PASS: usize = 32;
/// Fewer rows than this are reduced on the calling thread.
const PARALLEL_MIN: usize = 16;
/// Rows per parallel work item at most.
const PARALLEL_CHUNK: usize = 32;

/// Run `f(0..n)`, in parallel where the caller has workers.
pub(super) type Parallel<'a> = &'a dyn Fn(usize, &(dyn Fn(usize) + Sync));

/// Threads working for envelope calls in this process beside their callers'
/// own: helper threads ([`with_helpers`]: the exact replays and the
/// conversion of their rules work on their callers' threads and start
/// threads of their own beside them) and the envelope pool's threads that a
/// call's parallel work occupies beyond its caller's ([`install_bounded`]).
/// A call reserves only as many as keep this count within its bound
/// ([`Reserved::take`]). None waits for a thread: a call that finds none
/// free works on its caller's thread alone, and starts helpers as threads
/// come free ([`TopUp`]).
///
/// E2a: they ran on the fit's shared rayon pool (`envelope_pool`), whose
/// threads a replay's idle workers held parked on its board (Review D2 L4),
/// so concurrent envelopes waited for one another's replays, and a replay's
/// work could never use the pool itself.
static HELPERS: AtomicUsize = AtomicUsize::new(0);

#[cfg(test)]
thread_local! {
    /// Test switch: the count and bound that reservations on this thread
    /// ([`with_helpers`], [`install_bounded`]) use, instead of [`HELPERS`]
    /// and [`helper_cap`].
    pub(super) static HELPER_POOL: std::cell::Cell<Option<(&'static AtomicUsize, usize)>> =
        const { std::cell::Cell::new(None) };
}

/// The bound on [`HELPERS`]: one fewer than the threads this process may
/// run on at once (its CPU affinity and quota).
fn helper_cap() -> usize {
    static CAP: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *CAP.get_or_init(|| std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get).saturating_sub(1))
}

/// The threads the process's other work leaves free now by the CPU it uses
/// (E9a, Fix A), at least one and at most `workers`: the threads this
/// process may run on ([`helper_cap`] and one) less the cores every other
/// thread of it ran on over a short window, the calling thread aside. The
/// envelopes' helper count ([`free_helpers`]) sees only their own
/// reservations, so it told D0434's 105-master box (E8a) "16 threads free"
/// while the fit's sample workers kept about 11.5 cores busy and the box's
/// passes got about 2.9. Nor does it see whether the threads holding its
/// slots run: the F_p reconstruction calls a fit saturated only when both
/// leave fewer than half its workers free (E11), since D0434's 1,163-target
/// boundary call (E10) saw one slot of 16 free while the process ran on 4
/// to 12 cores. `None` where the threads' run times cannot be read
/// (not Linux), or in the tests unless [`TEST_CPU_BUSY`] gives the other
/// work's cores.
pub(super) fn cpu_free_threads(workers: usize) -> Option<usize> {
    let threads = helper_cap() + 1;
    #[cfg(test)]
    let busy = TEST_CPU_BUSY.get()?;
    #[cfg(not(test))]
    let busy = cpu_meter::busy_others()?;
    Some(((threads as f64 - busy).floor().max(1.0) as usize).min(workers.max(1)))
}

#[cfg(test)]
thread_local! {
    /// Test switch: the cores the process's other threads keep busy, for
    /// [`cpu_free_threads`] on this thread.
    pub(super) static TEST_CPU_BUSY: std::cell::Cell<Option<f64>> = const { std::cell::Cell::new(None) };
}

/// The cores this process's other threads run on (E9a, Fix A), from the
/// run times the kernel keeps per thread (`/proc/self/task/*/schedstat`,
/// nanoseconds on a CPU).
#[cfg(not(test))]
mod cpu_meter {
    use std::collections::HashMap;
    use std::sync::Mutex;
    use std::time::{Duration, Instant};

    /// The window over which the cores are measured when no recent reading
    /// is at hand, and how old a reading may be to serve as the window's
    /// start: an older one would count work that has ended (the caller's
    /// own helpers of a step before, say).
    const WINDOW: Duration = Duration::from_millis(25);
    const FRESH: Duration = Duration::from_secs(1);

    struct Reading {
        at: Instant,
        run: HashMap<u64, u64>,
    }

    static LAST: Mutex<Option<Reading>> = Mutex::new(None);

    /// Every thread's nanoseconds on a CPU, by thread id; `None` where none
    /// can be read.
    fn read() -> Option<HashMap<u64, u64>> {
        let mut run = HashMap::new();
        for entry in std::fs::read_dir("/proc/self/task").ok()?.flatten() {
            let Some(tid) = entry.file_name().to_str().and_then(|t| t.parse::<u64>().ok()) else { continue };
            let Ok(text) = std::fs::read_to_string(entry.path().join("schedstat")) else { continue };
            if let Some(ns) = text.split_whitespace().next().and_then(|v| v.parse::<u64>().ok()) {
                run.insert(tid, ns);
            }
        }
        (!run.is_empty()).then_some(run)
    }

    /// The calling thread's id.
    fn own_tid() -> Option<u64> {
        let link = std::fs::read_link("/proc/thread-self").ok()?;
        link.file_name()?.to_str()?.parse().ok()
    }

    /// The cores the other threads ran on between two readings.
    fn between(start: &Reading, end: &Reading, own: Option<u64>) -> f64 {
        let secs = end.at.duration_since(start.at).as_secs_f64();
        if secs <= 0.0 {
            return 0.0;
        }
        let ns: u64 = end
            .run
            .iter()
            .filter(|(tid, _)| Some(**tid) != own)
            .map(|(tid, &ns)| ns.saturating_sub(start.run.get(tid).copied().unwrap_or(ns)))
            .sum();
        ns as f64 / 1e9 / secs
    }

    pub(super) fn busy_others() -> Option<f64> {
        let own = own_tid();
        let previous = LAST.lock().unwrap_or_else(|p| p.into_inner()).take();
        let start = match previous {
            Some(reading) if reading.at.elapsed() >= WINDOW && reading.at.elapsed() <= FRESH => reading,
            _ => {
                let reading = Reading {
                    at: Instant::now(),
                    run: read()?,
                };
                std::thread::sleep(WINDOW);
                reading
            }
        };
        let end = Reading {
            at: Instant::now(),
            run: read()?,
        };
        let busy = between(&start, &end, own);
        *LAST.lock().unwrap_or_else(|p| p.into_inner()) = Some(end);
        Some(busy)
    }
}

/// The helper threads a call with `workers` workers would find free in
/// [`HELPERS`] now (a hint: no reservation), within the same bounds as
/// [`Reserved::take`]. The F_p reconstruction prices its passes on them
/// when the fit's other work holds most of them (E7.3) and keeps most of
/// its cores busy ([`cpu_free_threads`], E11).
pub(super) fn free_helpers(workers: usize) -> usize {
    let (count, cap) = {
        #[cfg(test)]
        let pool = HELPER_POOL.get();
        #[cfg(not(test))]
        let pool: Option<(&'static AtomicUsize, usize)> = None;
        pool.unwrap_or_else(|| (&HELPERS, helper_cap()))
    };
    cap.min(workers.saturating_sub(1)).saturating_sub(count.load(Atomic::Acquire))
}

/// Threads reserved in a count, returned when dropped (also when
/// unwinding).
struct Reserved {
    count: &'static AtomicUsize,
    /// The most the count may hold when this reservation grows.
    cap: usize,
    threads: usize,
}

impl Reserved {
    /// Up to `wanted` threads for a call with `workers` workers, as many as
    /// are free now. The count stays within [`helper_cap`] and `workers - 1`,
    /// so that the calls of a fit with `W` workers share `W - 1` threads
    /// beside their callers however many CPUs the machine has (Review E2a
    /// M2: before, an unpinned 16-worker fit on a 384-CPU host could start
    /// up to 383 helpers, beside the fit's own pool of 16).
    fn take(wanted: usize, workers: usize) -> Self {
        let (count, cap) = {
            #[cfg(test)]
            let pool = HELPER_POOL.get();
            #[cfg(not(test))]
            let pool: Option<(&'static AtomicUsize, usize)> = None;
            pool.unwrap_or_else(|| (&HELPERS, helper_cap()))
        };
        let mut reserved = Self {
            count,
            cap: cap.min(workers.saturating_sub(1)),
            threads: 0,
        };
        reserved.grow(wanted);
        reserved
    }

    /// Up to `more` threads beyond those held, as many as are free now;
    /// returns how many it added.
    fn grow(&mut self, more: usize) -> usize {
        let mut current = self.count.load(Atomic::Acquire);
        loop {
            let threads = more.min(self.cap.saturating_sub(current));
            if threads == 0 {
                return 0;
            }
            match self.count.compare_exchange_weak(current, current + threads, Atomic::AcqRel, Atomic::Acquire) {
                Ok(_) => {
                    self.threads += threads;
                    return threads;
                }
                Err(actual) => current = actual,
            }
        }
    }

    /// Whether a thread looks free now (no reservation: a hint).
    fn free(&self) -> bool {
        self.count.load(Atomic::Relaxed) < self.cap
    }

    /// Return the threads beyond the first `kept`.
    fn keep(&mut self, kept: usize) {
        if kept < self.threads {
            self.count.fetch_sub(self.threads - kept, Atomic::AcqRel);
            self.threads = kept;
        }
    }
}

impl Drop for Reserved {
    fn drop(&mut self) {
        self.count.fetch_sub(self.threads, Atomic::AcqRel);
    }
}

/// Starts more helpers of a [`with_helpers`] call while it runs (Review
/// E2a M1): its caller and its helpers top it up when they have work for
/// more threads than are working, so that a call that started while other
/// calls held every thread gets them as they come free, instead of keeping
/// the threads it found to its end.
pub(super) trait TopUp: Sync {
    /// Start as many more helpers as are free now, up to the call's
    /// `wanted` alive at once; returns how many it has started in all.
    fn top_up(&self) -> usize;
    /// The helpers the call has started so far.
    fn started(&self) -> usize;
}

/// What the threads of one [`with_helpers`] call share.
struct HelperCall<'env> {
    name: &'env str,
    helper: &'env (dyn Fn(usize, &dyn TopUp) + Sync),
    wanted: usize,
    /// The count and bound of `reserved`, read without its lock.
    count: &'static AtomicUsize,
    cap: usize,
    /// The helpers alive (each returns its thread when it ends).
    reserved: Mutex<Reserved>,
    /// The helpers started, alive or ended.
    started: AtomicUsize,
    panic: Mutex<Option<Box<dyn std::any::Any + Send>>>,
}

/// A [`with_helpers`] call's [`TopUp`] on one of its threads.
#[derive(Clone, Copy)]
struct Topper<'scope, 'env> {
    scope: &'scope std::thread::Scope<'scope, 'env>,
    call: &'env HelperCall<'env>,
}

impl TopUp for Topper<'_, '_> {
    fn top_up(&self) -> usize {
        let call = self.call;
        // No thread free (the usual case under load): no lock.
        if call.count.load(Atomic::Relaxed) >= call.cap {
            return call.started.load(Atomic::Acquire);
        }
        let mut reserved = call.reserved.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
        let alive = reserved.threads;
        if alive >= call.wanted || !reserved.free() {
            return call.started.load(Atomic::Acquire);
        }
        let got = reserved.grow(call.wanted - alive);
        let mut spawned = 0;
        for _ in 0..got {
            let k = call.started.load(Atomic::Acquire) + 1;
            let topper = *self;
            let started = std::thread::Builder::new().name(format!("{}-{k}", call.name)).spawn_scoped(self.scope, move || {
                let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| (topper.call.helper)(k, &topper)));
                let mut reserved = topper.call.reserved.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
                let alive = reserved.threads - 1;
                reserved.keep(alive);
                drop(reserved);
                if let Err(payload) = outcome {
                    topper.call.panic.lock().unwrap_or_else(|poisoned| poisoned.into_inner()).get_or_insert(payload);
                }
            });
            if started.is_err() {
                break;
            }
            call.started.fetch_add(1, Atomic::AcqRel);
            spawned += 1;
        }
        reserved.keep(alive + spawned);
        call.started.load(Atomic::Acquire)
    }

    fn started(&self) -> usize {
        self.call.started.load(Atomic::Acquire)
    }
}

/// Run `main` on this thread while `helper(k, top)` runs on scoped threads
/// named `name`, numbered from 1 as they start, at most `wanted` alive at
/// once and only as many as [`HELPERS`] has free for a call with `workers`
/// workers ([`Reserved::take`]). As many as are free start first; `main`
/// and the helpers start more as threads come free ([`TopUp::top_up`]),
/// and a helper returns its thread when it ends. Returns `main`'s result
/// and the helpers started, once every helper has finished. A helper's
/// panic resumes here, its payload intact, once all have finished;
/// `main`'s own panic, once the helpers have. The helpers must end once
/// `main` has returned or unwound, waiting for nothing only `main` provides
/// after that.
pub(super) fn with_helpers<R>(
    wanted: usize,
    workers: usize,
    name: &str,
    helper: &(dyn Fn(usize, &dyn TopUp) + Sync),
    main: impl FnOnce(&dyn TopUp) -> R,
) -> (R, usize) {
    let reserved = Reserved::take(0, workers);
    let call = HelperCall {
        name,
        helper,
        wanted,
        count: reserved.count,
        cap: reserved.cap,
        reserved: Mutex::new(reserved),
        started: AtomicUsize::new(0),
        panic: Mutex::new(None),
    };
    let result = std::thread::scope(|scope| {
        let topper = Topper { scope, call: &call };
        topper.top_up();
        main(&topper)
    });
    let HelperCall {
        reserved, started, panic, ..
    } = call;
    drop(reserved);
    if let Some(payload) = panic.into_inner().unwrap_or_else(|poisoned| poisoned.into_inner()) {
        std::panic::resume_unwind(payload);
    }
    (result, started.into_inner())
}

/// Run `f(0..n)` on `pool` with as many of its threads as the call may use
/// (Review E2a M2): one, plus as many as [`HELPERS`] has free for a call
/// with the pool's threads as its workers, reserved while `f` runs. The
/// caller waits for the pool, so the threads working for it are one pool
/// thread in its stead and the reserved ones: the envelope pool and the
/// helper threads together stay within a fit's workers, beside the callers'
/// own threads. Each pool thread takes the next item until none is left.
pub(super) fn install_bounded(pool: &rayon::ThreadPool, n: usize, f: &(dyn Fn(usize) + Sync)) {
    use rayon::prelude::*;
    if n == 0 {
        return;
    }
    let threads = pool.current_num_threads();
    let reserved = Reserved::take(n.min(threads) - 1, threads);
    let tasks = reserved.threads + 1;
    let next = AtomicUsize::new(0);
    pool.install(|| {
        (0..tasks).into_par_iter().for_each(|_| {
            loop {
                let item = next.fetch_add(1, Atomic::Relaxed);
                if item >= n {
                    break;
                }
                f(item);
            }
        })
    });
    drop(reserved);
}

/// `f` over `0..n` in ranges of `chunk`, in parallel where `parallel` has
/// workers; the outputs in order.
fn chunked<T: Send>(
    parallel: Parallel<'_>,
    n: usize,
    chunk: usize,
    f: &(dyn Fn(std::ops::Range<usize>) -> T + Sync),
) -> Vec<T> {
    let chunk = chunk.max(1);
    let items = n.div_ceil(chunk);
    let slots: Vec<Mutex<Option<T>>> = (0..items).map(|_| Mutex::new(None)).collect();
    parallel(items, &|item| {
        let out = f(item * chunk..((item + 1) * chunk).min(n));
        *slots[item].lock().unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(out);
    });
    slots
        .into_iter()
        .map(|slot| {
            slot.into_inner()
                .unwrap_or_else(|poisoned| poisoned.into_inner())
                .expect("every chunk ran")
        })
        .collect()
}

// ---------------------------------------------------------------------------
// The pivot table.

/// Where one pivot's entries lie in the arena; `len == 0`: no pivot.
#[derive(Clone, Copy, Debug)]
struct Slot {
    chunk: u32,
    offset: u32,
    len: u32,
}
const EMPTY: Slot = Slot {
    chunk: u32::MAX,
    offset: 0,
    len: 0,
};
/// Entries per arena chunk at most (a longer row gets a chunk of its own).
const CHUNK_ENTRIES: usize = 1 << 20;

/// Where a pivot table's arena ended when [`PivotTable::mark`] was taken.
#[derive(Clone, Copy, Debug)]
struct TableMark {
    chunks: usize,
    /// Entries of the last chunk then.
    last: usize,
    entries: usize,
    count: usize,
}

/// Monic pivot rows by lead, entries in increasing column, stored once in
/// chunked arenas of columns and values: 12 bytes per entry, no allocation
/// per pivot, and no chunk is ever reallocated.
#[derive(Clone, Default)]
pub(super) struct PivotTable {
    slots: Vec<Slot>,
    columns: Vec<Vec<u32>>,
    values: Vec<Vec<u64>>,
    entries: usize,
    count: usize,
}

impl PivotTable {
    fn new(unknowns: usize) -> Self {
        Self {
            slots: vec![EMPTY; unknowns],
            ..Default::default()
        }
    }
    #[inline]
    fn has(&self, lead: u32) -> bool {
        self.slots[lead as usize].len != 0
    }
    #[inline]
    fn get(&self, lead: u32) -> Option<(&[u32], &[u64])> {
        let slot = self.slots[lead as usize];
        if slot.len == 0 {
            return None;
        }
        let (chunk, start) = (slot.chunk as usize, slot.offset as usize);
        let end = start + slot.len as usize;
        Some((&self.columns[chunk][start..end], &self.values[chunk][start..end]))
    }
    /// Store `row` (sorted, nonzero) at its lead, made monic.
    fn insert_monic(&mut self, row: &[(u32, u64)]) -> u32 {
        let lead = row[0].0;
        debug_assert!(!self.has(lead), "pivots are written once");
        let scale = inv(row[0].1);
        let len = row.len();
        if self.columns.last().is_none_or(|c| c.capacity() - c.len() < len) {
            let capacity = CHUNK_ENTRIES.min(self.entries.max(4096)).max(len);
            self.columns.push(Vec::with_capacity(capacity));
            self.values.push(Vec::with_capacity(capacity));
        }
        let chunk = self.columns.len() - 1;
        let offset = self.columns[chunk].len();
        let (columns, values) = (&mut self.columns[chunk], &mut self.values[chunk]);
        for &(c, v) in row {
            columns.push(c);
            values.push(mul(v, scale));
        }
        self.slots[lead as usize] = Slot {
            chunk: chunk as u32,
            offset: offset as u32,
            len: len as u32,
        };
        self.entries += len;
        self.count += 1;
        lead
    }
    /// Renumber monotonically: column `c` becomes `map[c]`, of `unknowns`;
    /// a column mapped to `u32::MAX` is dropped (no pivot leads with it or
    /// holds it).
    fn renumber(&mut self, map: &[u32], unknowns: usize) {
        for chunk in &mut self.columns {
            for c in chunk.iter_mut() {
                debug_assert_ne!(map[*c as usize], u32::MAX, "a pivot holds a dropped column");
                *c = map[*c as usize];
            }
        }
        let mut slots = vec![EMPTY; unknowns];
        for (old, slot) in self.slots.iter().enumerate() {
            if map[old] == u32::MAX {
                debug_assert_eq!(slot.len, 0, "a dropped column leads a pivot");
                continue;
            }
            slots[map[old] as usize] = *slot;
        }
        self.slots = slots;
    }
    /// The end of the arena: every pivot inserted later lies past it, as
    /// pivots are appended in the order they are inserted.
    fn mark(&self) -> TableMark {
        TableMark {
            chunks: self.columns.len(),
            last: self.columns.last().map_or(0, Vec::len),
            entries: self.entries,
            count: self.count,
        }
    }
    /// Drop every pivot inserted since `mark`.
    fn rollback(&mut self, mark: TableMark) {
        for slot in &mut self.slots {
            let chunk = slot.chunk as usize;
            if slot.len != 0 && (chunk >= mark.chunks || (chunk + 1 == mark.chunks && slot.offset as usize >= mark.last)) {
                *slot = EMPTY;
            }
        }
        self.columns.truncate(mark.chunks);
        self.values.truncate(mark.chunks);
        if let Some(columns) = self.columns.last_mut() {
            columns.truncate(mark.last);
        }
        if let Some(values) = self.values.last_mut() {
            values.truncate(mark.last);
        }
        self.entries = mark.entries;
        self.count = mark.count;
    }
    /// Bytes held (arena capacity and slots).
    fn bytes(&self) -> usize {
        self.columns.iter().map(|c| c.capacity() * 4).sum::<usize>()
            + self.values.iter().map(|v| v.capacity() * 8).sum::<usize>()
            + self.slots.len() * std::mem::size_of::<Slot>()
    }
    /// [`Self::bytes`] by its pivots' lengths rather than the arena's
    /// capacities: a function of the pivots alone, as the deterministic cost
    /// decisions need (Review E2b-r2 L2).
    fn live_bytes(&self) -> usize {
        self.slots.iter().map(|s| s.len as usize).sum::<usize>() * 12 + self.slots.len() * std::mem::size_of::<Slot>()
    }
    #[cfg(test)]
    fn rows(&self) -> Vec<Option<Vec<(u32, u64)>>> {
        (0..self.slots.len() as u32)
            .map(|lead| {
                self.get(lead)
                    .map(|(c, v)| c.iter().copied().zip(v.iter().copied()).collect())
            })
            .collect()
    }
}

// ---------------------------------------------------------------------------
// The sparse accumulator.

/// A row being reduced: dense values over every column (zero where the row
/// has none) and a three-level bitset of the columns it touched, which
/// finds the next column in a few word operations.
struct Accumulator {
    values: Vec<u64>,
    bits: Vec<u64>,
    summary: Vec<u64>,
    top: Vec<u64>,
}

impl Accumulator {
    fn new(unknowns: usize) -> Self {
        let bits = unknowns.div_ceil(64).max(1);
        let summary = bits.div_ceil(64);
        Self {
            values: vec![0; unknowns],
            bits: vec![0; bits],
            summary: vec![0; summary],
            top: vec![0; summary.div_ceil(64)],
        }
    }
    #[inline]
    fn mark(&mut self, c: usize) {
        let w = c >> 6;
        let old = self.bits[w];
        let bit = 1u64 << (c & 63);
        if old & bit != 0 {
            return;
        }
        self.bits[w] = old | bit;
        if old == 0 {
            let s = w >> 6;
            let old = self.summary[s];
            self.summary[s] = old | (1u64 << (w & 63));
            if old == 0 {
                self.top[s >> 6] |= 1u64 << (s & 63);
            }
        }
    }
    #[inline]
    fn unmark(&mut self, c: usize) {
        let w = c >> 6;
        self.bits[w] &= !(1u64 << (c & 63));
        if self.bits[w] == 0 {
            let s = w >> 6;
            self.summary[s] &= !(1u64 << (w & 63));
            if self.summary[s] == 0 {
                self.top[s >> 6] &= !(1u64 << (s & 63));
            }
        }
    }
    /// The first touched column at or after `from`.
    #[inline]
    fn next(&self, from: usize) -> Option<usize> {
        let w = from >> 6;
        if w >= self.bits.len() {
            return None;
        }
        let m = self.bits[w] & (!0u64 << (from & 63));
        if m != 0 {
            return Some((w << 6) | m.trailing_zeros() as usize);
        }
        let w = self.next_word(w + 1)?;
        Some((w << 6) | self.bits[w].trailing_zeros() as usize)
    }
    fn next_word(&self, from: usize) -> Option<usize> {
        let s = from >> 6;
        if s >= self.summary.len() {
            return None;
        }
        let m = self.summary[s] & (!0u64 << (from & 63));
        if m != 0 {
            return Some((s << 6) | m.trailing_zeros() as usize);
        }
        let mut t = (s + 1) >> 6;
        if t >= self.top.len() {
            return None;
        }
        let mut m = self.top[t] & (!0u64 << ((s + 1) & 63));
        loop {
            if m != 0 {
                let s = (t << 6) | m.trailing_zeros() as usize;
                return Some((s << 6) | self.summary[s].trailing_zeros() as usize);
            }
            t += 1;
            if t >= self.top.len() {
                return None;
            }
            m = self.top[t];
        }
    }
}

/// Accumulators for the threads of one elimination; dropped with it.
struct Accumulators {
    unknowns: usize,
    free: Mutex<Vec<Accumulator>>,
}

impl Accumulators {
    fn new(unknowns: usize) -> Self {
        Self {
            unknowns,
            free: Mutex::new(Vec::new()),
        }
    }
    fn take(&self) -> Accumulator {
        self.free
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .pop()
            .unwrap_or_else(|| Accumulator::new(self.unknowns))
    }
    fn put(&self, accumulator: Accumulator) {
        self.free
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .push(accumulator);
    }
}

/// Reduce `row` (sorted, nonzero) by the monic pivots at its leading column
/// until none is there, or until its lead is `stop`; `used` records the
/// leads. The row is left sorted and nonzero (empty if it vanished). Returns
/// the number of pivot subtractions, each of which costs the pivot's length.
fn reduce_row(
    pivots: &PivotTable,
    acc: &mut Accumulator,
    row: &mut Vec<(u32, u64)>,
    mut used: Option<&mut Vec<u32>>,
    stop: Option<u32>,
) -> usize {
    let Some(&(first, _)) = row.first() else { return 0 };
    if !pivots.has(first) || stop == Some(first) {
        return 0;
    }
    for &(c, v) in row.iter() {
        acc.values[c as usize] = v;
        acc.mark(c as usize);
    }
    let mut operations = 0;
    let mut lead = first as usize;
    loop {
        let v = acc.values[lead];
        if v != 0 {
            if stop == Some(lead as u32) {
                break;
            }
            let Some((columns, values)) = pivots.get(lead as u32) else { break };
            // row -= v * pivot (the pivot is monic).
            if let Some(used) = used.as_deref_mut() {
                used.push(lead as u32);
            }
            operations += 1;
            acc.values[lead] = 0;
            for (&c, &p) in columns[1..].iter().zip(&values[1..]) {
                let slot = &mut acc.values[c as usize];
                *slot = sub(*slot, mul(v, p));
                acc.mark(c as usize);
            }
        }
        acc.unmark(lead);
        match acc.next(lead + 1) {
            Some(next) => lead = next,
            None => {
                row.clear();
                return operations;
            }
        }
    }
    row.clear();
    let mut column = Some(lead);
    while let Some(c) = column {
        let v = acc.values[c];
        if v != 0 {
            row.push((c as u32, v));
            acc.values[c] = 0;
        }
        acc.unmark(c);
        column = acc.next(c + 1);
    }
    operations
}

/// Counters of one elimination.
#[derive(Clone, Copy, Debug, Default)]
struct Statistics {
    /// Pivot subtractions in parallel rounds and on the calling thread.
    operations: [usize; 2],
    rounds: usize,
}

/// Eliminate one window of rows in their order (the first is row `base` of
/// the elimination) into `table`: each row is reduced at its leading column
/// until no pivot is there and then becomes that pivot (monic). `on_pivot`
/// receives each new pivot's lead and row index. With `parallel`, in rounds
/// with exactly the result of one row after the other.
fn eliminate_window(
    table: &mut PivotTable,
    rows: Vec<Vec<(u32, u64)>>,
    base: usize,
    on_pivot: &mut dyn FnMut(u32, usize),
    accumulators: &Accumulators,
    parallel: Option<Parallel<'_>>,
    statistics: &mut Statistics,
) {
    let mut acc = accumulators.take();
    let Some(parallel) = parallel else {
        for (k, mut row) in rows.into_iter().enumerate() {
            statistics.operations[1] += reduce_row(table, &mut acc, &mut row, None, None);
            if !row.is_empty() {
                let lead = table.insert_monic(&row);
                on_pivot(lead, base + k);
            }
        }
        accumulators.put(acc);
        return;
    };
    // Rows come easiest lead first, and reducing a row only moves its lead
    // to easier columns. Each round walks the pending rows in order:
    // * While every earlier row is final, a row is reduced here (at most
    //   `PARALLEL_PASS` of them per round) and becomes a pivot or vanishes,
    //   as one row after the other would.
    // * After that, a row whose lead has no pivot becomes that pivot if its
    //   lead is below the current lead of every earlier pending row: those
    //   rows' leads only grow, so none of them can become a pivot there, and
    //   one row after the other would make it a pivot unchanged. (In the
    //   first round this makes the first row of each lead a pivot.)
    // * Every other pending row whose lead has a pivot is then reduced in
    //   parallel as far as the table allows. Each pivot it meets was formed
    //   by an earlier row: a later row only becomes a pivot below the lead of
    //   every earlier pending row.
    // So every row meets exactly the pivots it meets one row after the
    // other, in the same order, and the pivots and their rows are those of
    // the sequential elimination.
    let mut pending: Vec<(u32, Vec<(u32, u64)>)> = rows
        .into_iter()
        .enumerate()
        .map(|(k, row)| ((base + k) as u32, row))
        .collect();
    let mut kept = Vec::with_capacity(pending.len());
    while !pending.is_empty() {
        statistics.rounds += 1;
        let mut floor = u32::MAX;
        let mut prefix = true;
        let mut serial = 0usize;
        let mut blocked: Vec<usize> = Vec::new();
        for (index, mut row) in pending.drain(..) {
            if prefix && serial < PARALLEL_PASS && row.first().is_some_and(|&(lead, _)| table.has(lead)) {
                statistics.operations[1] += reduce_row(table, &mut acc, &mut row, None, None);
                serial += 1;
            }
            let Some(&(lead, _)) = row.first() else { continue };
            if !table.has(lead) && lead < floor {
                table.insert_monic(&row);
                on_pivot(lead, index as usize);
                continue;
            }
            prefix = false;
            floor = floor.min(lead);
            if table.has(lead) {
                blocked.push(kept.len());
            }
            kept.push((index, row));
        }
        std::mem::swap(&mut pending, &mut kept);
        if blocked.is_empty() {
            continue;
        }
        if blocked.len() < PARALLEL_MIN {
            for &i in &blocked {
                statistics.operations[1] += reduce_row(table, &mut acc, &mut pending[i].1, None, None);
            }
            continue;
        }
        let mut work: Vec<Vec<(u32, u64)>> = blocked.iter().map(|&i| std::mem::take(&mut pending[i].1)).collect();
        let size = work.len().div_ceil(256).clamp(1, PARALLEL_CHUNK);
        let operations = AtomicUsize::new(0);
        {
            let frozen: &PivotTable = table;
            let chunks: Vec<Mutex<&mut [Vec<(u32, u64)>]>> = work.chunks_mut(size).map(Mutex::new).collect();
            parallel(chunks.len(), &|item| {
                let mut chunk = chunks[item].lock().unwrap_or_else(|poisoned| poisoned.into_inner());
                let mut acc = accumulators.take();
                let mut count = 0;
                for row in chunk.iter_mut() {
                    count += reduce_row(frozen, &mut acc, row, None, None);
                }
                accumulators.put(acc);
                operations.fetch_add(count, Atomic::Relaxed);
            });
        }
        statistics.operations[0] += operations.into_inner();
        for (&i, row) in blocked.iter().zip(work) {
            pending[i].1 = row;
        }
    }
    accumulators.put(acc);
}

/// Eliminate `rows` (sorted, easiest lead first) over `unknowns` columns in
/// windows of `window` rows: pivots and the row index of each.
#[cfg(test)]
fn echelon(
    rows: Vec<Vec<(u32, u64)>>,
    unknowns: usize,
    window: usize,
    parallel: Option<Parallel<'_>>,
) -> (PivotTable, Vec<u32>, Statistics) {
    let mut table = PivotTable::new(unknowns);
    let mut row_of_pivot = vec![u32::MAX; unknowns];
    let mut statistics = Statistics::default();
    let accumulators = Accumulators::new(unknowns);
    let mut rows = rows.into_iter();
    let mut base = 0;
    loop {
        let window_rows: Vec<_> = rows.by_ref().take(window.max(1)).collect();
        if window_rows.is_empty() {
            break;
        }
        let count = window_rows.len();
        eliminate_window(
            &mut table,
            window_rows,
            base,
            &mut |lead, index| row_of_pivot[lead as usize] = index as u32,
            &accumulators,
            parallel,
            &mut statistics,
        );
        base += count;
    }
    (table, row_of_pivot, statistics)
}

/// The expansion of the integral in column `first` onto the leaves (columns
/// without a pivot) at the modular point, by one sweep in increasing column:
/// every pivot tail holds only easier integrals.
fn expand(table: &PivotTable, acc: &mut Accumulator, first: u32) -> Vec<(u32, u64)> {
    let mut out = Vec::new();
    acc.values[first as usize] = 1;
    acc.mark(first as usize);
    let mut current = Some(first as usize);
    while let Some(c) = current {
        let value = std::mem::take(&mut acc.values[c]);
        acc.unmark(c);
        if value != 0 {
            match table.get(c as u32) {
                Some((columns, values)) => {
                    for (&child, &p) in columns[1..].iter().zip(&values[1..]) {
                        let slot = &mut acc.values[child as usize];
                        *slot = sub(*slot, mul(value, p));
                        acc.mark(child as usize);
                    }
                }
                None => out.push((c as u32, value)),
            }
        }
        current = acc.next(c + 1);
    }
    out
}

/// As [`expand`], expanding only through pivots marked in `structural` so
/// columns left to subsector searches or already-ruled level-loop pivots
/// remain leaves (matching `Program::walk` in [`reconstruct`]).
fn expand_structural(
    table: &PivotTable,
    structural: &[bool],
    acc: &mut Accumulator,
    first: u32,
) -> Vec<(u32, u64)> {
    let mut out = Vec::new();
    acc.values[first as usize] = 1;
    acc.mark(first as usize);
    let mut current = Some(first as usize);
    while let Some(c) = current {
        let value = std::mem::take(&mut acc.values[c]);
        acc.unmark(c);
        if value != 0 {
            match structural.get(c).copied().unwrap_or(false).then(|| table.get(c as u32)).flatten() {
                Some((columns, values)) => {
                    for (&child, &p) in columns[1..].iter().zip(&values[1..]) {
                        let slot = &mut acc.values[child as usize];
                        *slot = sub(*slot, mul(value, p));
                        acc.mark(child as usize);
                    }
                }
                None => out.push((c as u32, value)),
            }
        }
        current = acc.next(c + 1);
    }
    out
}

// ---------------------------------------------------------------------------
// Rows of a box.

/// What every elimination of one family shares: its source rows, the sector
/// solvers' orders and the box's sectors.
struct Context<'a, const N: usize> {
    sources: &'a SourceSystem<N>,
    rows: Rows<N>,
    orders: &'a HashMap<[bool; N], IntegralOrder<N>>,
    check: &'a (dyn Fn() -> Result<()> + Sync),
    parallel: Parallel<'a>,
    /// Threads `parallel` runs on (for the governed estimates).
    workers: usize,
    govern: Govern<'a>,
    /// Symmetry routes (a symmetry-routed box), if any, and the most route
    /// rows a box may hold.
    routes: Option<&'a Routes<'a, N>>,
    max_routes: usize,
    /// A single-sector search ([`reduce_sector`]): rows whose lead is easier
    /// than this integral are not eliminated. Reducing a row only moves its
    /// lead to easier columns, so no such row can form or reduce the pivot
    /// of an integral at least as hard (RustRed's own cutoff).
    cutoff: Option<[i16; N]>,
    /// Rows from which an elimination runs in parallel rounds.
    parallel_rows: usize,
    /// Progress lines of a large elimination.
    stage: &'a (dyn Fn(String) -> Result<()> + Sync),
}

/// Admit a heavy phase of the envelope (an elimination or a formation pass)
/// with the working set it estimates, in bytes: within a fit the fit's
/// [`crate::governor::admit_build`] (which admits estimates below
/// [`crate::governor::LARGE_BUILD`] at once), `Ok(None)` outside one. It is
/// called on the thread that offers the phase's parallel work, before that
/// work starts, and the reservation is held only while it runs: the
/// envelope's workers never wait for the governor, a lock or another build.
pub(super) type Govern<'a> = &'a dyn Fn(usize) -> Result<Option<crate::governor::Reservation>>;

/// The governed estimate of one elimination or formation pass: the pivot
/// table (12 bytes per entry; `entries` is the rows' own entries, which every
/// pivot, a reduced row, rarely exceeds), one sparse accumulator per worker
/// (8-byte values plus bitsets per unknown) and the column maps (`keys`,
/// `ids`, origins: about 64 bytes per unknown).
fn elimination_bytes(entries: usize, unknowns: usize, workers: usize) -> usize {
    entries
        .saturating_mul(12)
        .saturating_add(unknowns.saturating_mul(9).saturating_mul(workers.max(1) + 1))
        .saturating_add(unknowns.saturating_mul(64))
}

/// The modular source rows of a family, instantiated at seeds.
struct Rows<const N: usize> {
    templates: Vec<Vec<Template<N>>>,
    indices: [usize; N],
    sectors: ahash::HashSet<[bool; N]>,
    zero: ahash::HashSet<[bool; N]>,
}

impl<const N: usize> Rows<N> {
    fn set_seed(&self, values: &mut [u64], seed: &[i16; N]) {
        for (axis, &variable) in self.indices.iter().enumerate() {
            values[variable] = signed(i64::from(seed[axis]));
        }
    }
    /// The terms of source row `template` at `seed` (whose index values are
    /// in `values`) with a nonzero value, outside the zero sectors.
    fn terms(&self, template: usize, seed: &[i16; N], values: &[u64], out: &mut Vec<([i16; N], u64)>) {
        out.clear();
        for term in &self.templates[template] {
            let mut powers = [0i16; N];
            for axis in 0..N {
                powers[axis] = term.fixed[axis].unwrap_or(seed[axis] + term.offsets[axis]);
            }
            if self.zero.contains(&powers.map(|n| n > 0)) {
                continue;
            }
            let mut value = 0u64;
            for monomial in &term.monomials {
                let mut product = monomial.coefficient;
                for &(variable, exponent) in &monomial.exponents {
                    product = mul(product, pow(values[variable], u64::from(exponent)));
                }
                value = add(value, product);
            }
            if value != 0 {
                out.push((powers, value));
            }
        }
    }
    /// The modular row of source row `template` at `seed`, by column of
    /// `ids`: sorted, equal columns summed, zeros dropped.
    fn row(
        &self,
        ids: &ahash::HashMap<[i16; N], u32>,
        template: usize,
        seed: &[i16; N],
        values: &[u64],
        terms: &mut Vec<([i16; N], u64)>,
        out: &mut Vec<(u32, u64)>,
    ) {
        self.terms(template, seed, values, terms);
        out.clear();
        out.extend(terms.iter().map(|(powers, value)| (ids[powers], *value)));
        normalize(out);
    }
}

/// Integrals in the solvers' order: `Less` is harder. Integrals of
/// different sectors compare by sector-independent aggregates, so each
/// integral's own sector order gives one consistent total order. With
/// `rank_first` (the rank-1 check's elimination,
/// [`IncrementalEnvelope::rank_first`]) every integral with a numerator is
/// harder than every scalar integral, and the solvers' order ranks the
/// integrals within each of the two classes.
fn compare<const N: usize>(
    orders: &HashMap<[bool; N], IntegralOrder<N>>,
    rank_first: bool,
    a: &([i16; N], NativeIntegral<N>),
    b: &([i16; N], NativeIntegral<N>),
) -> Ordering {
    let numerator = |p: &[i16; N]| p.iter().any(|&n| n < 0);
    if rank_first && numerator(&a.0) != numerator(&b.0) {
        return if numerator(&a.0) { Ordering::Less } else { Ordering::Greater };
    }
    orders[&a.0.map(|n| n > 0)].compare(&a.1, &b.1).then_with(|| a.0.cmp(&b.0))
}

/// One row of the elimination before it is instantiated.
#[derive(Clone, Copy)]
struct Meta {
    lead: u32,
    len: u32,
    seed: u32,
    template: u16,
}

/// An [`IncrementalEnvelope`]'s extent before an extension, to undo it
/// ([`IncrementalEnvelope::rollback`]).
#[derive(Clone, Copy, Debug)]
struct Mark {
    seeds: usize,
    routes: usize,
    rows: usize,
    entries: usize,
    extensions: u32,
    table: TableMark,
}

/// A modular echelon form that grows by seeds ([`IncrementalEnvelope::extend`]):
/// the monic pivot of every lead the rows so far have, with the seed and
/// source row each came from. A later box adds only its new seeds' rows. In
/// any echelon form with distinct leads, the leads are the leading columns
/// of the row space in the fixed column order, which are unique; so the
/// leaves and the fully back-substituted target reductions are those of one
/// elimination of every row, and only the intermediate pivot rows can
/// differ. New integrals take their place in the order and every column is
/// renumbered, which keeps every pivot sorted.
///
/// The state is self-contained (its parameter point and the orders of every
/// sector it has seen), so a family can keep it between derivative rounds:
/// a later call with the same sources may extend it by its new seeds only.
/// The coordinator's hook is one opaque slot per family (`DagEntry`), e.g.
/// `Option<Box<dyn Any + Send>>` holding an `IncrementalEnvelope<N>`, charged
/// at [`IncrementalEnvelope::bytes`]. A copy (`Clone`) carries the
/// `per_sector` `masters` check's rank-1 seeds (D5b), so that the state kept
/// for later calls never holds them.
#[derive(Clone)]
pub(super) struct IncrementalEnvelope<const N: usize> {
    parameters: Vec<u64>,
    /// Integrals by column: 0 is the hardest.
    keys: Vec<[i16; N]>,
    ids: ahash::HashMap<[i16; N], u32>,
    seeds: Vec<[i16; N]>,
    table: PivotTable,
    /// (seed, source row) of each pivot's row, by lead.
    origin: Vec<(u32, u16)>,
    /// The elimination-order row index of each pivot, by lead.
    row_of_pivot: Vec<u32>,
    /// The extension that added each column, by column (see `extensions`).
    born: Vec<u32>,
    /// Extensions so far ([`Self::extend`] calls), undone ones aside.
    extensions: u32,
    orders: HashMap<[bool; N], IntegralOrder<N>>,
    rows: usize,
    entries: usize,
    pivoting: Duration,
    /// Building symmetry route rows, and the rest of the row setup (reached
    /// integrals, column order, row leads) before elimination.
    routing: Duration,
    setup: Duration,
    statistics: Statistics,
    /// Symmetry route rows (a symmetry-routed box), by index.
    routes: Vec<RouteRow<N>>,
    /// Every routed-sector integral met so far: its route row, or none
    /// (no verified descending route; it stays a leaf).
    route_of: ahash::HashMap<[i16; N], Option<u32>>,
    /// Columns in the rank-first order ([`compare`]): every integral with a
    /// numerator before (harder than) every scalar one, the solvers' order
    /// within each class. A pivot leads with its hardest column, so the
    /// pivot of a scalar integral holds scalar integrals only: the scalar
    /// pivots span every scalar relation of the rows (their elimination
    /// ideal), scalar targets reduce onto scalar leaves only, and their
    /// rules descend in the solvers' order. The rows with a numerator only
    /// help to form them. Only the `masters` check's rank-1 elimination runs
    /// in this order (E1); such a state is kept only beside its box, in the
    /// box's kept entry ([`kept::store`]).
    rank_first: bool,
    /// Force the parallel rounds below `PARALLEL_ROWS` (tests).
    #[cfg(test)]
    force_window: Option<usize>,
}

impl<const N: usize> IncrementalEnvelope<N> {
    fn new(parameters: Vec<u64>) -> Self {
        Self {
            parameters,
            keys: Vec::new(),
            ids: ahash::HashMap::default(),
            seeds: Vec::new(),
            table: PivotTable::default(),
            origin: Vec::new(),
            row_of_pivot: Vec::new(),
            born: Vec::new(),
            extensions: 0,
            orders: HashMap::new(),
            rows: 0,
            entries: 0,
            pivoting: Duration::ZERO,
            routing: Duration::ZERO,
            setup: Duration::ZERO,
            statistics: Statistics::default(),
            routes: Vec::new(),
            route_of: ahash::HashMap::default(),
            rank_first: false,
            #[cfg(test)]
            force_window: None,
        }
    }

    /// An empty state whose columns are in the rank-first order.
    fn new_rank_first(parameters: Vec<u64>) -> Self {
        Self {
            rank_first: true,
            ..Self::new(parameters)
        }
    }

    fn unknowns(&self) -> usize {
        self.keys.len()
    }

    /// Bytes held by the state.
    pub(super) fn bytes(&self) -> usize {
        self.table.bytes()
            + self.keys.capacity() * std::mem::size_of::<[i16; N]>()
            + self.ids.capacity() * (std::mem::size_of::<[i16; N]>() + 8)
            + self.seeds.capacity() * std::mem::size_of::<[i16; N]>()
            + self.origin.capacity() * 8
            + self.row_of_pivot.capacity() * 4
            + self.born.capacity() * 4
            + self
                .routes
                .iter()
                .map(|r| 24 + r.terms.capacity() * std::mem::size_of::<([i16; N], u64)>())
                .sum::<usize>()
            + self.route_of.capacity() * (std::mem::size_of::<[i16; N]>() + 8)
    }

    /// [`Self::bytes`] by lengths instead of capacities: what the state
    /// structurally holds, the same in every run that eliminates the same
    /// rows, whatever the allocator did (Review E2b-r2 L2). The cost
    /// decisions of the F_p reconstruction use it ([`reconstruct`]).
    pub(super) fn structural_bytes(&self) -> usize {
        self.table.live_bytes()
            + self.keys.len() * std::mem::size_of::<[i16; N]>()
            + self.ids.len() * (std::mem::size_of::<[i16; N]>() + 8)
            + self.seeds.len() * std::mem::size_of::<[i16; N]>()
            + self.origin.len() * 8
            + self.row_of_pivot.len() * 4
            + self.born.len() * 4
            + self
                .routes
                .iter()
                .map(|r| 24 + r.terms.len() * std::mem::size_of::<([i16; N], u64)>())
                .sum::<usize>()
            + self.route_of.len() * (std::mem::size_of::<[i16; N]>() + 8)
    }

    /// The integrals of routed sectors that have no route row.
    fn unrouted(&self) -> usize {
        self.route_of.values().filter(|r| r.is_none()).count()
    }

    /// The modular row of route `index` by column, as `Rows::row` gives a
    /// source row.
    fn route_row(&self, index: u32, out: &mut Vec<(u32, u64)>) {
        out.clear();
        out.extend(self.routes[index as usize].terms.iter().map(|(p, v)| (self.ids[p], *v)));
        normalize(out);
    }

    /// Eliminate the rows of `seeds` on top of the pivots so far; with
    /// symmetry routes also the route rows of every routed-sector integral
    /// they or `wanted` (targets) reach. `Err` names a row that leaves the
    /// box's sectors (the state is then unusable).
    fn extend(
        &mut self,
        cx: &Context<'_, N>,
        seeds: Vec<[i16; N]>,
        wanted: &[[i16; N]],
    ) -> Result<std::result::Result<(), String>> {
        // Every pivot so far descends in the order it was eliminated in. A
        // sector whose order changed (another `bubble_subloops` setting, say)
        // would give rules that do not descend in this call's solvers' order:
        // decline instead of keeping the old order.
        if let Some(sector) = order_conflict(&self.orders, cx.orders) {
            return Ok(Err(format!(
                "the box being extended orders sector {sector:?} differently from this call's solvers"
            )));
        }
        for (sector, order) in cx.orders {
            self.orders.entry(*sector).or_insert_with(|| order.clone());
        }
        let generation = self.extensions;
        self.extensions += 1;
        let rows = &cx.rows;
        let setup_started = Instant::now();
        let first_seed = self.seeds.len();
        let count = seeds.len();
        // 1. Every integral the new rows reach.
        let found = chunked(cx.parallel, count, 64, &|range| {
            let mut values = self.parameters.clone();
            let mut terms = Vec::new();
            let mut keys = ahash::HashSet::default();
            for s in range {
                let seed = &seeds[s];
                rows.set_seed(&mut values, seed);
                for template in 0..rows.templates.len() {
                    rows.terms(template, seed, &values, &mut terms);
                    for (powers, _) in &terms {
                        if !rows.sectors.contains(&powers.map(|n| n > 0)) {
                            return Err(format!(
                                "a row of seed {seed:?} reaches {powers:?}, outside the targets' nonzero subsectors"
                            ));
                        }
                        if !self.ids.contains_key(powers) {
                            keys.insert(*powers);
                        }
                    }
                }
            }
            Ok(keys)
        });
        (cx.check)()?;
        let mut new = ahash::HashSet::default();
        for keys in found {
            match keys {
                Ok(keys) => new.extend(keys),
                Err(reason) => return Ok(Err(reason)),
            }
        }
        self.seeds.extend(seeds);
        // 1b. The symmetry routes of the routed-sector integrals reached.
        let first_route = self.routes.len();
        let routing_started = Instant::now();
        if let Some(routes) = cx.routes
            && let Err(reason) = self.route(cx, routes, &mut new, wanted)?
        {
            return Ok(Err(reason));
        }
        let routing = routing_started.elapsed();
        self.routing += routing;
        // 2. Their columns in the solvers' order; renumber the old ones.
        if !new.is_empty() {
            let numeric = |p: [i16; N]| NativeIntegral::numeric(p).map(|i| (p, i)).map_err(super::native_error);
            let mut new = new.into_iter().map(numeric).collect::<Result<Vec<_>>>()?;
            new.sort_unstable_by(|a, b| compare(&self.orders, self.rank_first, a, b));
            let old = std::mem::take(&mut self.keys);
            let mut keys = Vec::with_capacity(old.len() + new.len());
            let mut map = vec![0u32; old.len()];
            let mut new = new.into_iter().peekable();
            for (index, key) in old.iter().enumerate() {
                let key = numeric(*key)?;
                while let Some(next) = new.next_if(|n| compare(&self.orders, self.rank_first, n, &key) == Ordering::Less) {
                    keys.push(next.0);
                }
                map[index] = keys.len() as u32;
                keys.push(key.0);
            }
            keys.extend(new.map(|n| n.0));
            let unknowns = keys.len();
            if !old.is_empty() {
                self.table.renumber(&map, unknowns);
                let mut origin = vec![(u32::MAX, 0u16); unknowns];
                let mut row_of_pivot = vec![u32::MAX; unknowns];
                let mut born = vec![generation; unknowns];
                for (index, &to) in map.iter().enumerate() {
                    origin[to as usize] = self.origin[index];
                    row_of_pivot[to as usize] = self.row_of_pivot[index];
                    born[to as usize] = self.born[index];
                }
                self.origin = origin;
                self.row_of_pivot = row_of_pivot;
                self.born = born;
            } else {
                self.table = PivotTable::new(unknowns);
                self.origin = vec![(u32::MAX, 0u16); unknowns];
                self.row_of_pivot = vec![u32::MAX; unknowns];
                self.born = vec![generation; unknowns];
            }
            self.ids = keys.iter().enumerate().map(|(r, p)| (*p, r as u32)).collect();
            self.keys = keys;
        }
        (cx.check)()?;
        // 3. Each new row's lead and length; sorted easiest lead first,
        // shorter rows first among equal leads, otherwise in seed order.
        let metas = chunked(cx.parallel, count, 64, &|range| {
            let mut values = self.parameters.clone();
            let (mut terms, mut row) = (Vec::new(), Vec::new());
            let mut out = Vec::new();
            for s in range {
                let seed = &self.seeds[first_seed + s];
                rows.set_seed(&mut values, seed);
                for template in 0..rows.templates.len() {
                    rows.row(&self.ids, template, seed, &values, &mut terms, &mut row);
                    if let Some(&(lead, _)) = row.first() {
                        out.push(Meta {
                            lead,
                            len: row.len() as u32,
                            seed: (first_seed + s) as u32,
                            template: template as u16,
                        });
                    }
                }
            }
            out
        });
        let mut metas: Vec<Meta> = metas.into_iter().flatten().collect();
        let mut row = Vec::new();
        for index in first_route..self.routes.len() {
            self.route_row(index as u32, &mut row);
            if let Some(&(lead, _)) = row.first() {
                metas.push(Meta {
                    lead,
                    len: row.len() as u32,
                    seed: index as u32,
                    template: ROUTE,
                });
            }
        }
        if let Some(cutoff) = cx.cutoff {
            let numeric = |p: [i16; N]| NativeIntegral::numeric(p).map(|i| (p, i)).map_err(super::native_error);
            let cutoff = numeric(cutoff)?;
            let mut failed = None;
            let threshold = self.keys.partition_point(|key| match numeric(*key) {
                Ok(key) => compare(&self.orders, self.rank_first, &key, &cutoff) != Ordering::Greater,
                Err(error) => {
                    failed.get_or_insert(error);
                    false
                }
            });
            if let Some(error) = failed {
                return Err(error);
            }
            metas.retain(|m| (m.lead as usize) < threshold);
        }
        metas.sort_by(|a, b| b.lead.cmp(&a.lead).then(a.len.cmp(&b.len)));
        self.entries += metas.iter().map(|m| m.len as usize).sum::<usize>();
        (cx.check)()?;
        // 4. Instantiate and eliminate the rows one window at a time.
        let row_count = metas.len();
        let setup = setup_started.elapsed().saturating_sub(routing);
        self.setup += setup;
        if row_count >= ROUTE_NOTE_ROWS {
            (cx.stage)(format!(
                "envelope: {} new route rows built in {:.1} s, {row_count} rows over {} unknowns set up in {:.1} s; eliminating",
                self.routes.len() - first_route,
                routing.as_secs_f64(),
                self.unknowns(),
                setup.as_secs_f64(),
            ))?;
        }
        #[cfg(test)]
        let forced = self.force_window;
        #[cfg(not(test))]
        let forced: Option<usize> = None;
        let parallel = forced.is_some() || row_count >= cx.parallel_rows;
        let window = forced.unwrap_or(if parallel { PARALLEL_WINDOW } else { row_count.max(1) });
        let accumulators = Accumulators::new(self.unknowns());
        let new_entries: usize = metas.iter().map(|m| m.len as usize).sum();
        let workers = if parallel { cx.workers } else { 1 };
        let _admitted = (cx.govern)(elimination_bytes(
            self.table.entries.saturating_add(new_entries),
            self.unknowns(),
            workers,
        ))?;
        let started = Instant::now();
        let base = self.rows;
        let mut start = 0usize;
        while start < row_count {
            (cx.check)()?;
            let end = (start + window).min(row_count);
            let window_rows: Vec<Vec<(u32, u64)>> = chunked(cx.parallel, end - start, 128, &|range| {
                let mut values = self.parameters.clone();
                let mut terms = Vec::new();
                range
                    .map(|k| {
                        let meta = metas[start + k];
                        let mut row = Vec::with_capacity(meta.len as usize);
                        if meta.template == ROUTE {
                            self.route_row(meta.seed, &mut row);
                        } else {
                            let seed = &self.seeds[meta.seed as usize];
                            rows.set_seed(&mut values, seed);
                            rows.row(&self.ids, usize::from(meta.template), seed, &values, &mut terms, &mut row);
                        }
                        debug_assert_eq!(row.len(), meta.len as usize);
                        row
                    })
                    .collect::<Vec<_>>()
            })
            .into_iter()
            .flatten()
            .collect();
            let (origin, row_of_pivot) = (&mut self.origin, &mut self.row_of_pivot);
            eliminate_window(
                &mut self.table,
                window_rows,
                base + start,
                &mut |lead, index| {
                    let meta = metas[index - base];
                    origin[lead as usize] = (meta.seed, meta.template);
                    row_of_pivot[lead as usize] = index as u32;
                },
                &accumulators,
                parallel.then_some(cx.parallel),
                &mut self.statistics,
            );
            start = end;
        }
        self.pivoting += started.elapsed();
        self.rows += row_count;
        Ok(Ok(()))
    }

    /// The state's extent, for [`Self::rollback`].
    fn mark(&self) -> Mark {
        Mark {
            seeds: self.seeds.len(),
            routes: self.routes.len(),
            rows: self.rows,
            entries: self.entries,
            extensions: self.extensions,
            table: self.table.mark(),
        }
    }

    /// Undo every extension since `mark` was taken: drop their pivots,
    /// seeds and route rows, and the columns they added (renumbering the
    /// others), so that the state is the one `mark` was taken of, its
    /// timings and counters aside. Pivots are written once and an extension
    /// only adds pivots (at leads that had none), so the pivots before
    /// `mark` are those of the state then; and no earlier pivot or route
    /// holds a column added since. A routed integral met since `mark` is
    /// such a column, so its route goes too and a later extension that
    /// meets it routes it again. An extension that declined (`Ok(Err)`:
    /// its rows reach outside the sectors, or its routes outgrow
    /// `max_routes`) has added seeds and routes but no column or pivot, and
    /// is undone alike. The capacity the extension grew is released, so
    /// that [`Self::bytes`] (by which a kept box is bounded) is at most what
    /// it was at `mark` (Review E2a L4); the pivot table's last chunk keeps
    /// the capacity it had then.
    fn rollback(&mut self, mark: Mark) {
        self.table.rollback(mark.table);
        for lead in 0..self.row_of_pivot.len() {
            if self.row_of_pivot[lead] != u32::MAX && self.row_of_pivot[lead] as usize >= mark.rows {
                debug_assert!(!self.table.has(lead as u32), "a pivot of an undone row is left");
                self.row_of_pivot[lead] = u32::MAX;
                self.origin[lead] = (u32::MAX, 0);
            }
        }
        if self.born.iter().any(|&born| born >= mark.extensions) {
            let mut map = vec![u32::MAX; self.keys.len()];
            let mut unknowns = 0u32;
            for (column, &born) in self.born.iter().enumerate() {
                if born < mark.extensions {
                    map[column] = unknowns;
                    unknowns += 1;
                }
            }
            self.table.renumber(&map, unknowns as usize);
            let kept = |column: usize| map[column] != u32::MAX;
            let keys = std::mem::take(&mut self.keys);
            self.keys = keys.into_iter().enumerate().filter(|&(c, _)| kept(c)).map(|(_, k)| k).collect();
            let origin = std::mem::take(&mut self.origin);
            self.origin = origin.into_iter().enumerate().filter(|&(c, _)| kept(c)).map(|(_, o)| o).collect();
            let rows = std::mem::take(&mut self.row_of_pivot);
            self.row_of_pivot = rows.into_iter().enumerate().filter(|&(c, _)| kept(c)).map(|(_, r)| r).collect();
            let born = std::mem::take(&mut self.born);
            self.born = born.into_iter().filter(|&b| b < mark.extensions).collect();
            self.keys.shrink_to_fit();
            self.origin.shrink_to_fit();
            self.row_of_pivot.shrink_to_fit();
            self.born.shrink_to_fit();
            self.ids = self.keys.iter().enumerate().map(|(r, p)| (*p, r as u32)).collect();
        }
        self.seeds.truncate(mark.seeds);
        self.seeds.shrink_to_fit();
        self.routes.truncate(mark.routes);
        self.routes.shrink_to_fit();
        let ids = &self.ids;
        debug_assert!(
            self.route_of
                .iter()
                .all(|(key, r)| !ids.contains_key(key) || r.is_none_or(|r| (r as usize) < mark.routes)),
            "a column kept refers to a route of an undone extension"
        );
        self.route_of
            .retain(|key, r| ids.contains_key(key) && r.is_none_or(|r| (r as usize) < mark.routes));
        self.route_of.shrink_to_fit();
        self.rows = mark.rows;
        self.entries = mark.entries;
        self.extensions = mark.extensions;
    }

    /// The modular row of pivot `lead` as it was instantiated.
    fn origin_row(&self, rows: &Rows<N>, lead: u32, values: &mut [u64], terms: &mut Vec<([i16; N], u64)>) -> Vec<(u32, u64)> {
        let (seed, template) = self.origin[lead as usize];
        let mut row = Vec::new();
        if template == ROUTE {
            self.route_row(seed, &mut row);
            return row;
        }
        let seed = &self.seeds[seed as usize];
        rows.set_seed(values, seed);
        rows.row(&self.ids, usize::from(template), seed, values, terms, &mut row);
        row
    }

    /// Route every routed-sector integral among the new columns `new` and
    /// `wanted` that has not been met, and the routed integrals its route
    /// reaches in turn, adding every route term to `new`. `Err` when the
    /// routes outgrow `max_equations` rows.
    fn route(
        &mut self,
        cx: &Context<'_, N>,
        routes: &Routes<'_, N>,
        new: &mut ahash::HashSet<[i16; N]>,
        wanted: &[[i16; N]],
    ) -> Result<std::result::Result<(), String>> {
        let rows = &cx.rows;
        let exact = ExactRows::new(cx.sources, &self.parameters);
        let routed = |p: &[i16; N]| routes.representative.contains_key(&p.map(|n| n > 0));
        for w in wanted {
            if !self.ids.contains_key(w) && !rows.zero.contains(&w.map(|n| n > 0)) {
                new.insert(*w);
            }
        }
        let mut queued: ahash::HashSet<[i16; N]> = ahash::HashSet::default();
        let mut frontier: Vec<[i16; N]> = new
            .iter()
            .chain(wanted)
            .filter(|p| routed(p) && !self.route_of.contains_key(*p))
            .copied()
            .filter(|p| queued.insert(*p))
            .collect();
        frontier.sort_unstable();
        let orders = &self.orders;
        // A route descends in the state's own column order: in the rank-first
        // order a scalar integral's route with a numerator term would not
        // lead with it, and the integral stays without a route (a leaf the
        // level loop searches).
        let rank_first = self.rank_first;
        let one_route = |key: &[i16; N]| -> Option<Vec<([i16; N], u64)>> {
            let order = orders.get(&key.map(|n| n > 0))?;
            let lhs = (*key, NativeIntegral::numeric(*key).ok()?);
            let terms = (routes.route)(key, order)?;
            let mut row = vec![(*key, 1u64)];
            for (powers, coefficient) in terms {
                let sector = powers.map(|n| n > 0);
                if rows.zero.contains(&sector) {
                    continue;
                }
                let rhs = (powers, NativeIntegral::numeric(powers).ok()?);
                if !rows.sectors.contains(&sector) || compare(orders, rank_first, &lhs, &rhs) != Ordering::Less {
                    return None;
                }
                let value = exact.value_of(&exact.adopt(&coefficient)?)?;
                row.push((powers, sub(0, value)));
            }
            Some(row)
        };
        while !frontier.is_empty() {
            (cx.check)()?;
            let routed_rows = chunked(cx.parallel, frontier.len(), 16, &|range| {
                range.map(|k| one_route(&frontier[k])).collect::<Vec<_>>()
            });
            let mut next = Vec::new();
            for (key, row) in frontier.iter().zip(routed_rows.into_iter().flatten()) {
                let Some(terms) = row else {
                    self.route_of.insert(*key, None);
                    continue;
                };
                for (powers, _) in &terms[1..] {
                    if !self.ids.contains_key(powers) {
                        new.insert(*powers);
                    }
                    if routed(powers) && !self.route_of.contains_key(powers) && queued.insert(*powers) {
                        next.push(*powers);
                    }
                }
                self.route_of.insert(*key, Some(self.routes.len() as u32));
                self.routes.push(RouteRow { terms });
            }
            if self.routes.len() > cx.max_routes {
                return Ok(Err(format!(
                    "the symmetry routes of the box reach more than {} integrals",
                    cx.max_routes
                )));
            }
            next.sort_unstable();
            frontier = next;
        }
        Ok(Ok(()))
    }

    fn expand(&self, acc: &mut Accumulator, first: u32) -> Vec<(u32, u64)> {
        expand(&self.table, acc, first)
    }

    fn expand_structural(&self, acc: &mut Accumulator, first: u32, structural: &[bool]) -> Vec<(u32, u64)> {
        expand_structural(&self.table, structural, acc, first)
    }

    /// Test audit of a rank-first state ([`Self::rank_first`]) for scalar
    /// targets with `structural` pivots: its scalar pivots holding an
    /// integral with a numerator, its structural integrals (pivots and
    /// leaves) with a numerator, and its routes of scalar integrals with a
    /// numerator term. The rank-first order makes all three zero.
    #[cfg(test)]
    fn rank_first_audit(&self, structural: &[bool]) -> [usize; 3] {
        let numerator = |p: &[i16; N]| p.iter().any(|&n| n < 0);
        let mut audit = [0; 3];
        for (column, key) in self.keys.iter().enumerate() {
            if let Some((columns, _)) = self.table.get(column as u32)
                && !numerator(key)
                && columns.iter().any(|&c| numerator(&self.keys[c as usize]))
            {
                audit[0] += 1;
            }
            if structural[column] && numerator(key) {
                audit[1] += 1;
            }
        }
        audit[2] = self
            .routes
            .iter()
            .filter(|route| !numerator(&route.key()) && route.terms.iter().any(|(p, _)| numerator(p)))
            .count();
        audit
    }

    /// Every pivot in the targets' pivot tails, whatever the values.
    fn structural(&self, targets: &[[i16; N]]) -> Vec<bool> {
        let mut structural = vec![false; self.unknowns()];
        let mut stack: Vec<u32> = targets.iter().filter_map(|t| self.ids.get(t).copied()).collect();
        while let Some(node) = stack.pop() {
            if std::mem::replace(&mut structural[node as usize], true) {
                continue;
            }
            if let Some((columns, _)) = self.table.get(node) {
                stack.extend(columns[1..].iter().copied().filter(|&c| !structural[c as usize]));
            }
        }
        structural
    }

    /// The formation of every pivot that forming the `structural` pivots
    /// needs (recursively), by reducing each one's row again against the
    /// final table up to its own lead: pivots are written once, so it meets
    /// the pivots it met in the elimination, in the same order.
    fn formation(
        &self,
        cx: &Context<'_, N>,
        structural: &[bool],
    ) -> Result<std::result::Result<BTreeMap<u32, Vec<u32>>, String>> {
        let accumulators = Accumulators::new(self.unknowns());
        // A formation pass holds no pivots of its own: accumulators and maps.
        let _admitted = (cx.govern)(elimination_bytes(0, self.unknowns(), cx.workers))?;
        let rows = &cx.rows;
        let mut formation: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        let mut frontier: Vec<u32> = (0..self.unknowns() as u32)
            .filter(|&i| structural[i as usize] && self.table.has(i))
            .collect();
        while !frontier.is_empty() {
            (cx.check)()?;
            let formed = chunked(cx.parallel, frontier.len(), 16, &|range| {
                let mut acc = accumulators.take();
                let mut values = self.parameters.clone();
                let mut terms = Vec::new();
                let out = range
                    .map(|k| {
                        let lead = frontier[k];
                        let mut row = self.origin_row(rows, lead, &mut values, &mut terms);
                        let mut used = Vec::new();
                        reduce_row(&self.table, &mut acc, &mut row, Some(&mut used), Some(lead));
                        (row.first().map(|e| e.0) == Some(lead)).then_some(used)
                    })
                    .collect::<Vec<_>>();
                accumulators.put(acc);
                out
            });
            let mut next = BTreeSet::new();
            for (&lead, used) in frontier.iter().zip(formed.into_iter().flatten()) {
                let Some(used) = used else {
                    return Ok(Err(format!(
                        "the row of the pivot of {:?} does not reduce to it again",
                        self.keys[lead as usize]
                    )));
                };
                next.extend(used.iter().copied().filter(|u| !formation.contains_key(u)));
                formation.insert(lead, used);
            }
            frontier = next.into_iter().filter(|u| !formation.contains_key(u)).collect();
        }
        Ok(Ok(formation))
    }
}

/// A sector both maps order, ordered differently by them.
fn order_conflict<const N: usize>(
    own: &HashMap<[bool; N], IntegralOrder<N>>,
    orders: &HashMap<[bool; N], IntegralOrder<N>>,
) -> Option<[bool; N]> {
    orders
        .iter()
        .find(|(sector, order)| own.get(*sector).is_some_and(|own| own != *order))
        .map(|(sector, _)| *sector)
}

// ---------------------------------------------------------------------------
// The exact replay.

/// The exact source rows of a family at the seeds of an envelope.
struct ExactRows<'a, const N: usize> {
    sources: &'a SourceSystem<N>,
    indices: [usize; N],
    positions: Vec<usize>,
    zero_poly: CoefficientPolynomial,
    one: CoefficientPolynomial,
    point: Vec<u64>,
    /// Rational functions of the parameters with factorized denominators,
    /// in which the replay eliminates.
    field: ExactField,
}

impl<'a, const N: usize> ExactRows<'a, N> {
    fn new(sources: &'a SourceSystem<N>, parameters: &[u64]) -> Self {
        let variables = sources.coefficient_variables();
        let indices = *sources.index_variables();
        let positions: Vec<usize> = (0..variables.len()).filter(|v| !indices.contains(v)).collect();
        let parameter_variables = Arc::new(positions.iter().map(|&v| variables[v].clone()).collect::<Vec<_>>());
        let field = ExactField::new(parameter_variables.clone());
        let zero_poly = CoefficientPolynomial::new(&Z, None, parameter_variables);
        let one = zero_poly.one();
        let point: Vec<u64> = positions.iter().map(|&v| parameters[v]).collect();
        Self {
            sources,
            indices,
            positions,
            zero_poly,
            one,
            point,
            field,
        }
    }

    fn evaluate(&self, poly: &CoefficientPolynomial) -> u64 {
        let mut total = 0u64;
        for monomial in poly {
            let mut product = integer_mod(monomial.coefficient);
            for (variable, &e) in monomial.exponents.iter().enumerate() {
                if e > 0 {
                    product = mul(product, pow(self.point[variable], u64::from(e)));
                }
            }
            total = add(total, product);
        }
        total
    }

    fn value_of(&self, c: &Coefficient) -> Option<u64> {
        let denominator = self.evaluate(&c.denominator);
        (denominator != 0).then(|| mul(self.evaluate(&c.numerator), inv(denominator)))
    }

    /// `c` at the modular point, if its denominator does not vanish there.
    fn exact_value_of(&self, c: &Exact) -> Option<u64> {
        exact_value(c, &|poly| self.evaluate(poly))
    }

    /// A symmetry route's coefficient (in the family's coefficient map) in
    /// the parameter map of these rows; none when its denominator is not a
    /// constant (a route needs no guard) or it has a variable that is no
    /// parameter of the source rows.
    fn adopt(&self, c: &Coefficient) -> Option<Coefficient> {
        if !c.denominator.is_constant() || c.denominator.is_zero() {
            return None;
        }
        let parameters = self.zero_poly.get_vars_ref();
        let map: Vec<Option<usize>> = c
            .numerator
            .get_vars_ref()
            .iter()
            .map(|v| parameters.iter().position(|w| w == v))
            .collect();
        let mut numerator = self.zero_poly.clone();
        for monomial in &c.numerator {
            let mut exponents = vec![0u16; parameters.len()];
            for (variable, &e) in monomial.exponents.iter().enumerate() {
                if e > 0 {
                    exponents[map[variable]?] = e;
                }
            }
            numerator.append_monomial(monomial.coefficient.clone(), &exponents);
        }
        let denominator = self.zero_poly.constant(c.denominator.get_constant());
        Some(<Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
            numerator,
            denominator,
            &Z,
            true,
        ))
    }

    /// The exact route row `k - T(k)` of routed integral `key` by column of
    /// `ids`, transported again: the same terms as its modular row.
    fn route_row(
        &self,
        ids: &ahash::HashMap<[i16; N], u32>,
        zero: &ahash::HashSet<[bool; N]>,
        routes: &Routes<'_, N>,
        orders: &HashMap<[bool; N], IntegralOrder<N>>,
        key: &[i16; N],
    ) -> std::result::Result<Vec<(u32, Exact)>, String> {
        let gone = || format!("the symmetry route of {key:?} no longer transports exactly");
        let order = orders.get(&key.map(|n| n > 0)).ok_or_else(gone)?;
        let terms = (routes.route)(key, order).ok_or_else(gone)?;
        let one = <Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
            self.one.clone(),
            self.one.clone(),
            &Z,
            false,
        );
        let mut row: BTreeMap<u32, Coefficient> = BTreeMap::new();
        row.insert(*ids.get(key).ok_or_else(gone)?, one);
        for (powers, coefficient) in terms {
            if zero.contains(&powers.map(|n| n > 0)) {
                continue;
            }
            let coefficient = self.adopt(&coefficient).ok_or_else(gone)?;
            let Some(&id) = ids.get(&powers) else {
                return Err(format!("route term {powers:?} of {key:?} has no modular image"));
            };
            match row.entry(id) {
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(-coefficient);
                }
                std::collections::btree_map::Entry::Occupied(mut entry) => {
                    let value = &*entry.get() - &coefficient;
                    entry.insert(value);
                }
            }
        }
        Ok(row
            .into_iter()
            .filter(|(_, c)| !c.is_zero())
            .map(|(id, c)| (id, Exact::from_num_den(c.numerator, c.denominator)))
            .collect())
    }

    /// The exact row of source row `template` at `seed`, by column of `ids`.
    fn row(
        &self,
        ids: &ahash::HashMap<[i16; N], u32>,
        zero: &ahash::HashSet<[bool; N]>,
        seed: &[i16; N],
        template: usize,
    ) -> std::result::Result<Vec<(u32, Exact)>, String> {
        let mut row: BTreeMap<u32, CoefficientPolynomial> = BTreeMap::new();
        for term in &self.sources.rows()[template] {
            let mut powers = [0i16; N];
            for axis in 0..N {
                let power = term.integral.powers()[axis];
                powers[axis] = if power.is_symbolic() {
                    seed[axis] + power.value()
                } else {
                    power.value()
                };
            }
            if zero.contains(&powers.map(|n| n > 0)) {
                continue;
            }
            let mut poly = self.zero_poly.clone();
            for monomial in &term.coefficient {
                let mut c = monomial.coefficient.clone();
                let mut exponents = vec![0u16; self.positions.len()];
                for (variable, &e) in monomial.exponents.iter().enumerate() {
                    if e == 0 {
                        continue;
                    }
                    if let Some(axis) = self.indices.iter().position(|&i| i == variable) {
                        let base = Integer::from(i64::from(seed[axis]));
                        for _ in 0..e {
                            c = &c * &base;
                        }
                    } else {
                        let k = self.positions.iter().position(|&p| p == variable).expect("parameter");
                        exponents[k] = e;
                    }
                }
                if !c.is_zero() {
                    poly.append_monomial(c, &exponents);
                }
            }
            if poly.is_zero() {
                continue;
            }
            let Some(&id) = ids.get(&powers) else {
                return Err(format!(
                    "exact row term {powers:?} has no modular image (a coefficient vanishes at the modular point)"
                ));
            };
            let slot = row.entry(id).or_insert_with(|| self.zero_poly.clone());
            *slot = &*slot + &poly;
        }
        Ok(row
            .into_iter()
            .filter(|(_, p)| !p.is_zero())
            .map(|(id, p)| (id, Exact::from_num_den(p, self.one.clone())))
            .collect())
    }
}

/// `c` modulo the prime with its polynomials evaluated by `evaluate`, if its
/// denominator does not vanish there.
fn exact_value(c: &Exact, evaluate: &dyn Fn(&CoefficientPolynomial) -> u64) -> Option<u64> {
    let c = c.as_rational();
    let mut denominator = integer_mod(&c.denom_coeff);
    for (base, power) in &c.denominators {
        denominator = mul(denominator, pow(evaluate(base), *power as u64));
    }
    (denominator != 0).then(|| mul(mul(integer_mod(&c.numer_coeff), evaluate(&c.numerator)), inv(denominator)))
}

/// `1 / c` for a nonzero `c`: its numerator, factorized, becomes the
/// denominator.
fn exact_inverse(c: &Exact) -> Exact {
    let c = c.as_rational();
    let mut numerator = c.numerator.constant(c.denom_coeff.clone());
    for (base, power) in &c.denominators {
        numerator = numerator * &base.pow(*power);
    }
    Exact::from_num_den(numerator, c.numerator.clone().mul_coeff(c.numer_coeff.clone()))
}

/// Total degree of `p` (`0` for a constant or zero polynomial).
fn total_degree(p: &CoefficientPolynomial) -> usize {
    if p.is_constant() {
        return 0;
    }
    p.exponents_iter()
        .map(|e| e.iter().map(|&x| usize::from(x)).sum::<usize>())
        .max()
        .unwrap_or(0)
}

/// A formed exact row as canonical rational functions, its entry 0 (the
/// monic lead) without guards and, when `collect_guards` is set, the others
/// recording their factored nonconstant denominator bases. A row longer than
/// [`CANONICAL_PART`] (the last pivots of D2603 part0 have thousands of
/// entries) is converted in parts of that many entries spread by `spread`;
/// the entries and guards do not depend on it.
fn canonical_row(
    row: Vec<(u32, Exact)>,
    collect_guards: bool,
    spread: Parallel<'_>,
) -> (Vec<(u32, Coefficient)>, ahash::HashSet<CoefficientPolynomial>) {
    // Entries `first..` of the row, with the guards they record.
    let convert = |part: Vec<(u32, Exact)>, first: usize| {
        let mut local = ahash::HashSet::default();
        let entries: Vec<(u32, Coefficient)> = part
            .into_iter()
            .enumerate()
            .map(|(i, (column, c))| {
                let rational = if !collect_guards || first + i == 0 {
                    exact_rational(&c)
                } else {
                    exact_rational_with_guards(&c, &mut local)
                };
                (column, rational)
            })
            .collect();
        (entries, local)
    };
    if row.len() <= CANONICAL_PART {
        return convert(row, 0);
    }
    let len = row.len();
    let mut rest = row.into_iter();
    let parts: Vec<Mutex<Vec<(u32, Exact)>>> = (0..len.div_ceil(CANONICAL_PART))
        .map(|_| Mutex::new(rest.by_ref().take(CANONICAL_PART).collect()))
        .collect();
    drop(rest);
    let done = chunked(spread, parts.len(), 1, &|range| {
        let part = std::mem::take(&mut *parts[range.start].lock().unwrap_or_else(|poisoned| poisoned.into_inner()));
        convert(part, range.start * CANONICAL_PART)
    });
    let mut entries = Vec::with_capacity(len);
    let mut local = ahash::HashSet::default();
    for (part, guards) in done {
        entries.extend(part);
        local.extend(guards);
    }
    (entries, local)
}

/// `c` with its denominator expanded, in lowest terms: the canonical
/// rational function the rules carry.
fn exact_rational(c: &Exact) -> Coefficient {
    let c = c.as_rational();
    let mut denominator = c.numerator.constant(c.denom_coeff.clone());
    for (base, power) in &c.denominators {
        denominator = denominator * &base.pow(*power);
    }
    <Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
        c.numerator.clone().mul_coeff(c.numer_coeff.clone()),
        denominator,
        &Z,
        true,
    )
}

/// [`exact_rational`], also recording into `guards` the nonconstant polynomial
/// factors whose vanishing locus equals that of the canonical denominator.
///
/// Over the integral domain `Z[params]`, `from_num_den(..., true)` divides out
/// `g = gcd(N, D_raw)`, so `deg(D_raw) == deg(D_red)` holds if and only if `g`
/// is a nonzero constant; in that case `D_red` equals `prod base^power` up to
/// a nonzero rational scalar and has the exact same zero locus as the set of
/// nonconstant `base` factors. Should any nonconstant factor have cancelled
/// during canonicalization, the reduced denominator itself is recorded instead.
fn exact_rational_with_guards(
    c: &Exact,
    guards: &mut ahash::HashSet<CoefficientPolynomial>,
) -> Coefficient {
    let rational = exact_rational(c);
    if !rational.denominator.is_constant() {
        let factorized = c.as_rational();
        let factored_degree = factorized
            .denominators
            .iter()
            .filter(|(base, power)| *power > 0 && !base.is_constant())
            .try_fold(0usize, |acc, (base, power)| {
                acc.checked_add(total_degree(base).checked_mul(*power)?)
            });
        if factored_degree == Some(total_degree(&rational.denominator)) {
            for (base, power) in &factorized.denominators {
                if *power > 0 && !base.is_constant() && !guards.contains(base) {
                    guards.insert(base.clone());
                }
            }
        } else if !guards.contains(&rational.denominator) {
            guards.insert(rational.denominator.clone());
        }
    }
    rational
}

/// When a formation spreads a subtraction over the replay's idle workers
/// (`run`, [`replay_counted`]'s `spread`): after a subtraction of at least `after`,
/// for a pivot of at least `entries` entries past its lead.
#[derive(Clone, Copy)]
struct Spread<'a> {
    run: Parallel<'a>,
    after: Duration,
    entries: usize,
}

impl<'a> Spread<'a> {
    fn new(run: Parallel<'a>) -> Self {
        Self {
            run,
            after: Duration::from_micros(200),
            entries: 16,
        }
    }
}

/// The exact pivot of `lead` from its exact source `row`: the row reduced by
/// the exact pivots `used` of its modular formation, in order, and made
/// monic, over rational functions with factorized denominators (`field`):
/// a product only divides out shared denominator factors and a sum only
/// lifts to their least common multiple, where a canonical rational function
/// would expand its denominator and take a multivariate gcd on every
/// operation. The row is a sparse map updated in place, so a subtraction
/// touches only the pivot's columns. `Err` when it leaves the formation or
/// differs from the modular pivot (`columns`, `values`) at the modular point
/// (`value_of`); `name` names a column. Checks for cancellation every 64
/// subtractions. A subtraction after one that took long enough computes its
/// new entries (they are independent) with `spread`.
#[allow(clippy::too_many_arguments)]
fn form_exact(
    field: &ExactField,
    row: Vec<(u32, Exact)>,
    used: &[&Vec<(u32, Exact)>],
    lead: u32,
    (columns, values): (&[u32], &[u64]),
    value_of: &dyn Fn(&Exact) -> Option<u64>,
    check: &(dyn Fn() -> Result<()> + Sync),
    name: &dyn Fn(u32) -> String,
    spread: Spread<'_>,
) -> Result<std::result::Result<Vec<(u32, Exact)>, String>> {
    /// Pivot entries (past the lead) per spread item.
    const SPREAD_ITEM: usize = 4;
    let mut row: BTreeMap<u32, Exact> = row.into_iter().collect();
    let minus_one = {
        let one = field.one();
        let one = &one.as_rational().numerator;
        Exact::from_num_den(one.constant(Integer::from(-1)), one.clone())
    };
    let mut last_step = Duration::ZERO;
    for (step, pivot) in used.iter().enumerate() {
        if step % 64 == 63 {
            check()?;
        }
        let started = Instant::now();
        let factor = match row.pop_first() {
            Some((head, factor)) if head == pivot[0].0 => field.mul(&factor, &minus_one),
            _ => {
                return Ok(Err(format!(
                    "the exact row for modular lead {} leaves its modular formation",
                    name(lead)
                )));
            }
        };
        let entries = &pivot[1..];
        if last_step >= spread.after && entries.len() >= spread.entries {
            // Each new entry is `old + factor * entry` from this step's row.
            let new: Vec<std::sync::OnceLock<Exact>> = entries.iter().map(|_| std::sync::OnceLock::new()).collect();
            {
                let old: Vec<Option<&Exact>> = entries.iter().map(|(column, _)| row.get(column)).collect();
                (spread.run)(entries.len().div_ceil(SPREAD_ITEM), &|item| {
                    for k in item * SPREAD_ITEM..((item + 1) * SPREAD_ITEM).min(entries.len()) {
                        let product = field.mul(&factor, &entries[k].1);
                        let value = match old[k] {
                            Some(old) => field.add(old, &product),
                            None => product,
                        };
                        new[k].set(value).ok().expect("one item per entry");
                    }
                });
            }
            for ((column, _), value) in entries.iter().zip(new) {
                let value = value.into_inner().expect("every item ran");
                if value.is_zero() {
                    row.remove(column);
                } else {
                    row.insert(*column, value);
                }
            }
            last_step = started.elapsed();
            continue;
        }
        for (column, entry) in entries {
            let product = field.mul(&factor, entry);
            match row.entry(*column) {
                std::collections::btree_map::Entry::Vacant(vacant) => {
                    vacant.insert(product);
                }
                std::collections::btree_map::Entry::Occupied(mut occupied) => {
                    let sum = field.add(occupied.get(), &product);
                    if sum.is_zero() {
                        occupied.remove();
                    } else {
                        *occupied.get_mut() = sum;
                    }
                }
            }
        }
        last_step = started.elapsed();
    }
    let Some((&head, scale)) = row.first_key_value() else {
        return Ok(Err(format!("the exact row for modular lead {} vanishes", name(lead))));
    };
    if head != lead {
        return Ok(Err(format!("the exact row for modular lead {} leads with {}", name(lead), name(head))));
    }
    let scale = exact_inverse(scale);
    let row: Vec<(u32, Exact)> = row
        .into_iter()
        .map(|(column, entry)| (column, if column == lead { field.one() } else { field.mul(&entry, &scale) }))
        .collect();
    let same = columns.len() == row.len()
        && columns
            .iter()
            .zip(values)
            .zip(&row)
            .all(|((&c, &v), b)| c == b.0 && value_of(&b.1) == Some(v));
    if !same {
        return Ok(Err(format!("the exact pivot of {} differs from its modular image", name(lead))));
    }
    Ok(Ok(row))
}


/// Distinct nonconstant denominator guard factors interned across an exact replay.
#[derive(Default)]
struct GuardTable {
    index: ahash::HashMap<CoefficientPolynomial, u32>,
    bases: Vec<CoefficientPolynomial>,
}

impl GuardTable {
    fn intern(&mut self, poly: CoefficientPolynomial) -> u32 {
        if let Some(&id) = self.index.get(&poly) {
            return id;
        }
        let id = u32::try_from(self.bases.len()).expect("fewer than 2^32 guard bases");
        self.bases.push(poly.clone());
        self.index.insert(poly, id);
        id
    }
}

/// The exact pivots of the structural columns, their interned factored
/// denominator guards (when collected), and how many rows were replayed at
/// how many formation depths; or the targets' rules by F_p reconstruction
/// (`reconstructed`: its primes and points).
struct Replayed {
    pivots: BTreeMap<u32, (Vec<(u32, Coefficient)>, Vec<u32>)>,
    guard_bases: Vec<CoefficientPolynomial>,
    rows: usize,
    depths: usize,
    /// The helper threads the replay started beside its caller's.
    helpers: usize,
    reconstructed: Option<String>,
}

/// The order in which the exact replay forms its pivots: every pivot after
/// the pivots its modular formation used.
struct Schedule {
    /// The replayed leads by modular row.
    leads: Vec<u32>,
    /// By position in `leads`: the positions of the pivots its formation
    /// uses, in formation order.
    uses: Vec<Vec<u32>>,
    /// By position: the positions whose formation uses it.
    users: Vec<Vec<u32>>,
    /// By position: its place in the depth-by-depth order (one more than the
    /// deepest pivot its formation uses), which decides the first error.
    rank: Vec<u32>,
    /// By position: the estimated work of the longest chain of formations
    /// from it to a last pivot, its own included (pivot entries met).
    height: Vec<u64>,
    depths: usize,
}

impl Schedule {
    /// The schedule of `formation`; `leads` by modular row; `work` the
    /// estimated work of one formation.
    fn new(leads: Vec<u32>, formation: &BTreeMap<u32, Vec<u32>>, work: impl Fn(u32) -> u64) -> Self {
        let position: HashMap<u32, u32> = leads.iter().enumerate().map(|(k, &lead)| (lead, k as u32)).collect();
        let uses: Vec<Vec<u32>> = leads
            .iter()
            .map(|lead| formation[lead].iter().map(|used| position[used]).collect())
            .collect();
        let mut users = vec![Vec::new(); leads.len()];
        let mut depth = vec![0usize; leads.len()];
        for (k, used) in uses.iter().enumerate() {
            for &u in used {
                // A formation only meets pivots of earlier rows.
                assert!((u as usize) < k, "a formation uses the pivot of a later row");
                users[u as usize].push(k as u32);
                depth[k] = depth[k].max(depth[u as usize] + 1);
            }
        }
        let depths = depth.iter().max().map_or(0, |d| d + 1);
        let mut by_depth: Vec<u32> = (0..leads.len() as u32).collect();
        by_depth.sort_by_key(|&k| depth[k as usize]);
        let mut rank = vec![0u32; leads.len()];
        for (r, &k) in by_depth.iter().enumerate() {
            rank[k as usize] = r as u32;
        }
        let mut height = vec![0u64; leads.len()];
        for k in (0..leads.len()).rev() {
            let below = users[k].iter().map(|&u| height[u as usize]).max().unwrap_or(0);
            height[k] = work(leads[k]).saturating_add(below);
        }
        Self {
            leads,
            uses,
            users,
            rank,
            height,
            depths,
        }
    }
}

/// What a replay worker records while it holds the schedule's lock.
struct ReplayBoard {
    /// Formable positions, longest remaining chain first, then by rank.
    ready: std::collections::BinaryHeap<(u64, std::cmp::Reverse<u32>, u32)>,
    running: usize,
    formed: usize,
    /// The rank and reason of the first disagreement so far: no position
    /// of this rank or later starts any more.
    error: Option<(u32, String)>,
    failed: Option<crate::Error>,
    panicked: bool,
    /// Items of running formations that idle workers may take.
    helps: Vec<Arc<Help>>,
}

/// The independent items of one step of a running formation, offered to the
/// replay's idle workers ([`replay_counted`]'s `spread`). Every item is claimed once,
/// by the formation's own worker or a helper, and the formation waits until
/// every claimed item has finished before its step (which `job` borrows)
/// ends; a late helper claims past `len` and never calls `job`.
struct Help {
    /// The step's `Fn(item)`, its lifetime erased: called only for claimed
    /// items below `len`, which all finish before the step returns.
    job: *const (dyn Fn(usize) + Sync + 'static),
    len: usize,
    next: AtomicUsize,
    finished: AtomicUsize,
    panic: Mutex<Option<Box<dyn std::any::Any + Send>>>,
}

// SAFETY: `job` is only dereferenced for claimed items below `len`, while the
// step that owns it waits for them (see `Help`); everything else is atomic or
// locked.
unsafe impl Send for Help {}
unsafe impl Sync for Help {}

impl Help {
    /// Run items until none is left; true if this call finished the last.
    fn run(&self) -> bool {
        let mut last = false;
        loop {
            let item = self.next.fetch_add(1, Atomic::AcqRel);
            if item >= self.len {
                return last;
            }
            // SAFETY: `item < len` was claimed here, so the step still waits.
            let job = unsafe { &*self.job };
            if let Err(panic) = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| job(item))) {
                self.panic.lock().unwrap_or_else(|poisoned| poisoned.into_inner()).get_or_insert(panic);
            }
            last = self.finished.fetch_add(1, Atomic::AcqRel) + 1 == self.len;
        }
    }
}

/// Positions a replay forms per thread at least ([`replay_counted`]): a small
/// replay starts fewer threads.
const REPLAY_ROWS_PER_THREAD: usize = 16;

/// Entries of a structural pivot one worker makes canonical at a time, when
/// the replay that formed it has waiting workers ([`exact_pivots`]).
const CANONICAL_PART: usize = 256;

#[cfg(test)]
thread_local! {
    /// Test switch: the count of workers waiting for formable positions that
    /// the next replay started on this thread keeps ([`replay_counted`]'s
    /// `idle`), so that a test can wait until they wait instead of sleeping
    /// (Review E4 M2).
    static REPLAY_IDLE: std::cell::Cell<Option<&'static AtomicUsize>> = const { std::cell::Cell::new(None) };
}

/// [`replay_counted`] without its count of helpers.
#[cfg(test)]
fn replay<T: Send + Sync, U: Send>(
    schedule: &Schedule,
    keep: &[bool],
    workers: usize,
    form: &(dyn Fn(usize, &[&T], Parallel<'_>) -> Result<std::result::Result<T, String>> + Sync),
    finish: &(dyn Fn(T, Parallel<'_>) -> U + Sync),
) -> Result<std::result::Result<Vec<Option<U>>, String>> {
    replay_counted(schedule, keep, workers, form, finish, &AtomicUsize::new(0))
}

/// Form every position of `schedule` with `form` (given the values of the
/// positions its formation uses, in formation order) on up to `workers`
/// threads, the caller's and helpers of its own ([`with_helpers`]: as many
/// as the process has free for `workers`, and more as threads come free
/// while more positions are formable than workers wait), each position as
/// soon as the positions it uses are formed, the longest remaining chain of
/// work first. A value is
/// dropped after its last use, or given to `finish` there if `keep` holds
/// for it (on the worker that used it last, while others form; the values a
/// formation used last are finished together, spread over the waiting
/// workers). Returns the finished values by position, or the disagreement of
/// least rank: the one a replay depth by depth meets first, since every
/// position of a lesser rank is still formed after a disagreement. The
/// values do not depend on the order of formation.
///
/// `form` and `finish` get a `spread` that runs `f(0..n)` with the workers
/// that wait for formable positions (the end of a replay is often one long
/// chain of heavy formations, and D2603 part0's last formation used about
/// 14,000 pivots, which its worker finished alone), or on their own thread
/// when none waits.
///
/// Stores in `helpers` the helper threads it started beside the caller's
/// (reported in the envelope's summary).
fn replay_counted<T: Send + Sync, U: Send>(
    schedule: &Schedule,
    keep: &[bool],
    workers: usize,
    form: &(dyn Fn(usize, &[&T], Parallel<'_>) -> Result<std::result::Result<T, String>> + Sync),
    finish: &(dyn Fn(T, Parallel<'_>) -> U + Sync),
    helpers: &AtomicUsize,
) -> Result<std::result::Result<Vec<Option<U>>, String>> {
    use std::cmp::Reverse;
    let n = schedule.leads.len();
    let values: Vec<Mutex<Option<Arc<T>>>> = (0..n).map(|_| Mutex::new(None)).collect();
    let finished: Vec<Mutex<Option<U>>> = (0..n).map(|_| Mutex::new(None)).collect();
    // The last use of `k` has finished (and dropped its handle): drop or
    // finish its value.
    let release = |k: usize, spread: Parallel<'_>| {
        let value = values[k].lock().unwrap_or_else(|poisoned| poisoned.into_inner()).take();
        if keep[k] {
            let value = Arc::into_inner(value.expect("a kept value")).expect("no use of a released value is left");
            let value = finish(value, spread);
            *finished[k].lock().unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(value);
        }
    };
    let alone = |n: usize, f: &(dyn Fn(usize) + Sync)| (0..n).for_each(f);
    let waiting: Vec<AtomicUsize> = schedule.uses.iter().map(|u| AtomicUsize::new(u.len())).collect();
    let left: Vec<AtomicUsize> = schedule.users.iter().map(|u| AtomicUsize::new(u.len())).collect();
    let lock = |m: &Mutex<Option<Arc<T>>>| m.lock().unwrap_or_else(|poisoned| poisoned.into_inner()).clone();
    let entry = |k: usize| (schedule.height[k], Reverse(schedule.rank[k]), k as u32);
    let board = Mutex::new(ReplayBoard {
        ready: (0..n).filter(|&k| schedule.uses[k].is_empty()).map(entry).collect(),
        running: 0,
        formed: 0,
        error: None,
        failed: None,
        panicked: false,
        helps: Vec::new(),
    });
    let changed = std::sync::Condvar::new();
    let board_lock = || board.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
    // Workers waiting on `changed` for work.
    let own_idle = AtomicUsize::new(0);
    #[cfg(test)]
    let idle: &AtomicUsize = REPLAY_IDLE.get().unwrap_or(&own_idle);
    #[cfg(not(test))]
    let idle: &AtomicUsize = &own_idle;
    let spread = |len: usize, f: &(dyn Fn(usize) + Sync)| {
        if len < 2 || idle.load(Atomic::Acquire) == 0 {
            (0..len).for_each(f);
            return;
        }
        // SAFETY: only the lifetime is erased; this call returns only after
        // every claimed item below `len` has finished (`Help`).
        let job = unsafe {
            std::mem::transmute::<*const (dyn Fn(usize) + Sync + '_), *const (dyn Fn(usize) + Sync + 'static)>(f)
        };
        let help = Arc::new(Help {
            job,
            len,
            next: AtomicUsize::new(0),
            finished: AtomicUsize::new(0),
            panic: Mutex::new(None),
        });
        board_lock().helps.push(help.clone());
        changed.notify_all();
        help.run();
        let mut b = board_lock();
        while help.finished.load(Atomic::Acquire) < len {
            b = changed.wait(b).unwrap_or_else(|poisoned| poisoned.into_inner());
        }
        b.helps.retain(|h| !Arc::ptr_eq(h, &help));
        drop(b);
        if let Some(panic) = help.panic.lock().unwrap_or_else(|poisoned| poisoned.into_inner()).take() {
            std::panic::resume_unwind(panic);
        }
    };
    // Marks the board when a formation or its release/finish unwinds, so that
    // no worker waits for it; the panic resumes on the caller once every
    // worker is done.
    struct Unwind<'a>(&'a Mutex<ReplayBoard>, &'a std::sync::Condvar);
    impl Drop for Unwind<'_> {
        fn drop(&mut self) {
            if std::thread::panicking() {
                let mut board = self.0.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
                board.panicked = true;
                board.running -= 1;
                self.1.notify_all();
            }
        }
    }
    // The workers are the caller's thread and scoped helpers of this replay
    // ([`with_helpers`]), not a shared pool: an idle worker parks on
    // `changed` without holding a pool thread another replay or a nested
    // `join` could need (Review D2 L4), and a panic reaches the caller.
    let work = |_: usize, top: &dyn TopUp| {
        let mut b = board_lock();
        loop {
            if b.failed.is_some() || b.panicked {
                break;
            }
            let stop = b.error.as_ref().map_or(u32::MAX, |e| e.0);
            let next = loop {
                match b.ready.pop() {
                    Some((_, Reverse(rank), _)) if rank >= stop => continue,
                    next => break next.map(|(_, _, k)| k as usize),
                }
            };
            let Some(k) = next else {
                if b.running == 0 {
                    break;
                }
                if let Some(help) = b.helps.iter().find(|h| h.next.load(Atomic::Acquire) < h.len).cloned() {
                    drop(b);
                    let last = help.run();
                    b = board_lock();
                    if last {
                        changed.notify_all();
                    }
                    continue;
                }
                idle.fetch_add(1, Atomic::AcqRel);
                b = changed.wait(b).unwrap_or_else(|poisoned| poisoned.into_inner());
                idle.fetch_sub(1, Atomic::AcqRel);
                continue;
            };
            b.running += 1;
            // More formable positions than workers waiting for them: start
            // helpers as threads come free (Review E2a M1).
            let more = !b.ready.is_empty() && idle.load(Atomic::Acquire) == 0;
            drop(b);
            if more {
                top.top_up();
            }
            let unwind = Unwind(&board, &changed);
            let outcome = {
                let used: Vec<Arc<T>> = schedule.uses[k]
                    .iter()
                    .map(|&u| lock(&values[u as usize]).expect("a used value is kept until its last use"))
                    .collect();
                let refs: Vec<&T> = used.iter().map(|v| &**v).collect();
                let outcome = form(k, &refs, &spread);
                drop(refs);
                drop(used);
                outcome
            };
            let mut ready = Vec::new();
            let outcome = match outcome {
                Ok(Ok(value)) => {
                    *values[k].lock().unwrap_or_else(|poisoned| poisoned.into_inner()) = Some(Arc::new(value));
                    for &u in &schedule.users[k] {
                        if waiting[u as usize].fetch_sub(1, Atomic::AcqRel) == 1 {
                            ready.push(entry(u as usize));
                        }
                    }
                    if !ready.is_empty() {
                        // Its users may start while this worker releases.
                        let mut b = board_lock();
                        b.ready.extend(ready.drain(..));
                        drop(b);
                        changed.notify_all();
                    }
                    let mut last: Vec<usize> = schedule.uses[k]
                        .iter()
                        .map(|&u| u as usize)
                        .filter(|&u| left[u].fetch_sub(1, Atomic::AcqRel) == 1)
                        .collect();
                    if schedule.users[k].is_empty() {
                        last.push(k);
                    }
                    // One value is finished with the waiting workers, several
                    // are spread over them.
                    match *last {
                        [] => {}
                        [u] => release(u, &spread),
                        _ => spread(last.len(), &|i| release(last[i], &alone)),
                    }
                    Ok(Ok(()))
                }
                Ok(Err(reason)) => Ok(Err(reason)),
                Err(error) => Err(error),
            };
            std::mem::forget(unwind);
            b = board_lock();
            b.running -= 1;
            match outcome {
                Ok(Ok(())) => {
                    b.formed += 1;
                    b.ready.extend(ready);
                }
                Ok(Err(reason)) => {
                    let rank = schedule.rank[k];
                    if b.error.as_ref().is_none_or(|e| rank < e.0) {
                        b.error = Some((rank, reason));
                    }
                }
                Err(error) => {
                    b.failed.get_or_insert(error);
                }
            }
            changed.notify_all();
        }
        drop(b);
        changed.notify_all();
    };
    let threads = workers.clamp(1, n.div_ceil(REPLAY_ROWS_PER_THREAD).max(1));
    let ((), started) = with_helpers(threads - 1, workers, "envelope-replay", &work, |top| work(0, top));
    helpers.store(started, Atomic::Relaxed);
    let b = board.into_inner().unwrap_or_else(|poisoned| poisoned.into_inner());
    assert!(!b.panicked, "an exact formation panicked without unwinding to its caller");
    if let Some(error) = b.failed {
        return Err(error);
    }
    if let Some((_, reason)) = b.error {
        return Ok(Err(reason));
    }
    assert_eq!(b.formed, n, "every exact formation ran");
    Ok(Ok(finished
        .into_iter()
        .enumerate()
        .map(|(k, value)| {
            let value = value.into_inner().unwrap_or_else(|poisoned| poisoned.into_inner());
            assert_eq!(value.is_some(), keep[k], "a kept value is finished after its last use");
            value
        })
        .collect()))
}

/// A formed exact row, and the bytes of its values that the replay's watch
/// ([`reconstruct::Watch`]) counts while it lives (none unwatched).
struct Formed<'w> {
    row: Vec<(u32, Exact)>,
    bytes: usize,
    watch: Option<&'w reconstruct::Watch>,
}

impl Drop for Formed<'_> {
    fn drop(&mut self) {
        if let Some(watch) = self.watch {
            watch.release(self.bytes);
        }
    }
}

/// The heap bytes of a polynomial's terms: its coefficients and exponents,
/// and the limbs of its multi-precision coefficients.
fn polynomial_bytes(p: &CoefficientPolynomial) -> usize {
    let large: usize = p
        .coefficients
        .iter()
        .filter(|c| matches!(c, Integer::Large(_)))
        .map(|c| c.significant_bits().div_ceil(8) as usize + 16)
        .sum();
    p.coefficients.capacity() * std::mem::size_of::<Integer>() + p.exponents.capacity() * std::mem::size_of::<u16>() + large
}

/// The heap bytes of an exact row's values (factorized rational functions):
/// what an exact replay's watch counts for it.
fn exact_row_bytes(row: &[(u32, Exact)]) -> usize {
    row.iter()
        .map(|(_, c)| {
            let c = c.as_rational();
            std::mem::size_of::<(u32, Exact)>()
                + polynomial_bytes(&c.numerator)
                + c.denominators.iter().map(|(base, _)| polynomial_bytes(base) + 16).sum::<usize>()
        })
        .sum()
}

/// The heap bytes of a canonical row's values (rational functions).
fn canonical_row_bytes(row: &[(u32, Coefficient)]) -> usize {
    row.iter()
        .map(|(_, c)| std::mem::size_of::<(u32, Coefficient)>() + polynomial_bytes(&c.numerator) + polynomial_bytes(&c.denominator))
        .sum()
}

/// The exact pivots of the `structural` columns and every pivot forming them
/// needs, eliminated over rational functions of the parameters (factorized
/// denominators, [`form_exact`]) along their modular formation ([`replay_counted`]:
/// each pivot as soon as the pivots its formation uses are formed, in
/// parallel). A helper pivot is freed after its last use. `Err` names the
/// first disagreement with the modular rows, the one a replay depth by depth
/// meets first. Returns the structural exact pivots and how many rows were
/// replayed, at how many formation depths.
///
/// A `watch` ([`reconstruct::Watch`]) is told of every formation's work and
/// of the bytes its values hold while they live, and checked wherever the
/// replay checks for cancellation: a replay over its budget fails there with
/// the watch's error ([`reconstruct::Watch::tripped`] says why).
fn exact_pivots<'w, const N: usize>(
    cx: &Context<'_, N>,
    state: &IncrementalEnvelope<N>,
    formation: &BTreeMap<u32, Vec<u32>>,
    structural: &[bool],
    collect_guards: bool,
    watch: Option<&'w reconstruct::Watch>,
) -> Result<std::result::Result<Replayed, String>> {
    let exact = ExactRows::new(cx.sources, &state.parameters);
    let zero = &cx.rows.zero;
    let mut leads: Vec<u32> = formation.keys().copied().collect();
    leads.sort_unstable_by_key(|&lead| state.row_of_pivot[lead as usize]);
    // A formation's work: the entries of the pivots it meets and of its own.
    let entries = |lead: u32| state.table.get(lead).map_or(1, |(columns, _)| columns.len() as u64);
    let work = |lead: u32| formation[&lead].iter().map(|&used| entries(used)).sum::<u64>() + entries(lead);
    let schedule = Schedule::new(leads, formation, work);
    let keep: Vec<bool> = schedule.leads.iter().map(|&lead| structural[lead as usize]).collect();
    // Only these parts of the context are shared with the workers.
    let (cancelled, routes, stage) = (cx.check, cx.routes, cx.stage);
    // Each row checks for cancellation (and its watch) as it starts and
    // every 64 subtractions: a long exact formation can run for minutes
    // (D2302).
    let check = &|| -> Result<()> {
        cancelled()?;
        match watch {
            Some(watch) => watch.check(stage),
            None => Ok(()),
        }
    };
    let form = |k: usize, used: &[&Formed<'w>], spread: Parallel<'_>| -> Result<std::result::Result<Formed<'w>, String>> {
        check()?;
        let lead = schedule.leads[k];
        let (seed, template) = state.origin[lead as usize];
        let row = if template == ROUTE {
            let routes = routes.expect("route rows come from routes");
            // The route's own integral: its row may have been reduced
            // past it before it became a pivot.
            exact.route_row(&state.ids, zero, routes, &state.orders, &state.routes[seed as usize].key())
        } else {
            exact.row(&state.ids, zero, &state.seeds[seed as usize], usize::from(template))
        };
        let used: Vec<&Vec<(u32, Exact)>> = used.iter().map(|formed| &formed.row).collect();
        let formed = match row {
            Ok(row) => form_exact(
                &exact.field,
                row,
                &used,
                lead,
                state.table.get(lead).expect("modular pivot"),
                &|c| exact.exact_value_of(c),
                check,
                &|id| format!("{:?}", state.keys[id as usize]),
                Spread::new(spread),
            )?,
            Err(reason) => Err(reason),
        };
        Ok(formed.map(|row| {
            let bytes = watch.map_or(0, |watch| {
                let bytes = exact_row_bytes(&row);
                watch.formed(work(lead), bytes);
                bytes
            });
            Formed { row, bytes, watch }
        }))
    };
    let guard_table = Mutex::new(GuardTable::default());
    // A structural pivot becomes canonical rational functions once no later
    // formation uses it, while the replay goes on. When `collect_guards` is
    // set, each pivot also records its unique factored nonconstant denominator
    // bases so callers need not expand and deduplicate composite denominators.
    let canonical = |mut formed: Formed<'w>, spread: Parallel<'_>| -> (Vec<(u32, Coefficient)>, Vec<u32>) {
        let row = std::mem::take(&mut formed.row);
        drop(formed);
        let (entries, local) = canonical_row(row, collect_guards, spread);
        if let Some(watch) = watch {
            watch.kept(canonical_row_bytes(&entries), entries.len().saturating_sub(1));
        }
        let ids = if local.is_empty() {
            Vec::new()
        } else {
            let mut table = guard_table
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            local.into_iter().map(|poly| table.intern(poly)).collect()
        };
        (entries, ids)
    };
    let helpers = AtomicUsize::new(0);
    let formed = match replay_counted(&schedule, &keep, cx.workers, &form, &canonical, &helpers)? {
        Ok(formed) => formed,
        Err(reason) => return Ok(Err(reason)),
    };
    if schedule.leads.len() >= 10_000 {
        let _ = crate::allocator::trim();
    }
    let guard_bases = guard_table
        .into_inner()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
        .bases;
    Ok(Ok(Replayed {
        pivots: schedule
            .leads
            .iter()
            .zip(formed)
            .filter_map(|(&lead, row)| row.map(|row| (lead, row)))
            .collect(),
        reconstructed: None,
        guard_bases,
        rows: schedule.leads.len(),
        depths: schedule.depths,
        helpers: helpers.into_inner(),
    }))
}

// ---------------------------------------------------------------------------
// Boxes kept between calls.

/// Eliminated boxes kept between the calls of one process, so that a later
/// call on the same family (another target set, or a derivative round)
/// reuses them: one with the same sectors and bounds as it is, which is the
/// elimination it would do itself; with `per_sector` one over a subset of
/// its sectors as the start of its incremental elimination. A box's pivot
/// table is small (D2302's 2,057,880-row box: 5.8 million entries), so up to
/// `KEPT_BYTES` of them are kept, least recently used first out (at most
/// half the fit's memory budget when the request or the environment sets
/// one, [`cap`]), and all are dropped when the fit's table of symbolic
/// graphs sheds memory ([`shed`]).
///
/// A box is taken only when every one of its sectors has the order this call
/// gives it: a box eliminated in another order (another `bubble_subloops`
/// setting) has pivots that need not descend in this call's solvers' order.
pub(super) mod kept {
    use super::{Budgets, IncrementalEnvelope, Mark};
    use rustred::solver::IntegralOrder;
    use std::any::Any;
    use std::collections::HashMap;
    use std::sync::{Arc, Mutex};

    pub(crate) const KEPT_BYTES: usize = 1 << 30;
    const KEPT_ENTRIES: usize = 16;
    /// The most dots a kept box may hold above a call's own bound in one of
    /// its sectors, at that sector's rank bound, and still be taken ([`take`]).
    pub(crate) const RAISED_DOTS: usize = 2;
    /// A kept box of this many times a call's own box's equations or more is
    /// declined where the F_p reconstruction may pass over it ([`oversized`]).
    pub(crate) const OVERSIZED: u128 = 2;

    /// The kept boxes' byte bound for a fit with the memory budget `budget`:
    /// [`KEPT_BYTES`], or half a budget the request or environment set if
    /// that is less.
    pub(crate) fn cap(budget: Option<crate::MemoryBudget>) -> usize {
        #[cfg(test)]
        if let Some(cap) = CAP.get() {
            return cap;
        }
        match budget {
            Some(budget) if budget.source != crate::MemoryBudgetSource::Default && budget.bytes > 0 => {
                KEPT_BYTES.min(budget.bytes / 2)
            }
            _ => KEPT_BYTES,
        }
    }

    /// Whether `state` orders each of its sectors as `orders` does.
    fn same_orders<const N: usize>(
        state: &IncrementalEnvelope<N>,
        orders: &HashMap<[bool; N], IntegralOrder<N>>,
    ) -> bool {
        state.orders.iter().all(|(sector, order)| orders.get(sector) == Some(order))
    }

    struct Kept<const N: usize> {
        family: [u8; 32],
        sectors: Vec<[bool; N]>,
        budgets: Budgets,
        /// Eliminated by more than one extension (`per_sector`): its pivots
        /// need not be those of one elimination of the box.
        incremental: bool,
        state: Arc<IncrementalEnvelope<N>>,
    }

    /// The rank-first state of a box's `masters` check (`per_sector`), kept
    /// in the box's entry ([`Entry::rank_first`]): taken only with the box,
    /// never found. It holds the rows of the call's box and of its rank-1
    /// seeds, rolled back to before the check's dot seeds (Review E3 M2,
    /// L2); `boxed` marks where the box's seeds end, so that a later call
    /// can roll it back to the box alone.
    pub(super) struct RankFirst<const N: usize> {
        pub(super) state: IncrementalEnvelope<N>,
        pub(super) boxed: Mark,
    }

    struct Entry {
        /// Unique among the entries ever kept: a box is found again by it
        /// once [`take`] has chosen it outside the lock.
        id: u64,
        used: u64,
        /// The box's bytes.
        bytes: usize,
        kept: Box<dyn Any + Send + Sync>,
        /// The rank-first state kept beside the box ([`RankFirst`]) and its
        /// bytes. Rank-first states leave the store before any box does
        /// ([`trim`], Review E3 M1).
        rank_first: Option<(Box<dyn Any + Send + Sync>, usize)>,
    }

    impl Entry {
        fn held(&self) -> usize {
            self.bytes + self.rank_first.as_ref().map_or(0, |(_, bytes)| *bytes)
        }
    }

    static KEPT: Mutex<(u64, Vec<Entry>)> = Mutex::new((0, Vec::new()));

    /// Test record of a box this thread offered to keep (`store`), and of
    /// the rank-first state offered beside it, whether or not it fit under
    /// the cap (with `CAP` 0 nothing is kept, and every offered state is
    /// still recorded): the largest numerator rank of its seeds and of its
    /// held bounds, the most dots of its held bounds, its seed count, and
    /// whether it is a rank-first state.
    #[cfg(test)]
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(crate) struct Stored {
        pub seed_rank: usize,
        pub held_rank: usize,
        pub held_dots: usize,
        pub seeds: usize,
        /// Its distinct seeds: a seed the state holds is never added again.
        pub distinct: usize,
        pub rank_first: bool,
    }

    #[cfg(test)]
    thread_local! {
        pub(crate) static STORED: std::cell::RefCell<Vec<Stored>> = const { std::cell::RefCell::new(Vec::new()) };
        /// Test switch: the kept-box byte bound of calls on this thread.
        pub(crate) static CAP: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
        /// Test switch: a store of this thread's own instead of the
        /// process-wide one, which concurrent tests churn, so that a test can
        /// rely on a later call taking what an earlier one kept.
        static PRIVATE: std::cell::RefCell<Option<(u64, Vec<Entry>)>> = const { std::cell::RefCell::new(None) };
    }

    /// Test switch: run `f` with a store of this thread's own, empty at
    /// first.
    #[cfg(test)]
    pub(crate) fn private<R>(f: impl FnOnce() -> R) -> R {
        struct Restore;
        impl Drop for Restore {
            fn drop(&mut self) {
                PRIVATE.set(None);
            }
        }
        PRIVATE.set(Some((0, Vec::new())));
        let _restore = Restore;
        f()
    }

    fn with<R>(f: impl FnOnce(&mut u64, &mut Vec<Entry>) -> R) -> R {
        #[cfg(test)]
        if let Some(mut store) = PRIVATE.take() {
            store.0 += 1;
            let (clock, entries) = &mut store;
            let result = f(clock, entries);
            PRIVATE.set(Some(store));
            return result;
        }
        let mut guard = KEPT.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
        let (clock, entries) = &mut *guard;
        *clock += 1;
        f(clock, entries)
    }

    /// The box of exactly these sectors and bounds, eliminated at once.
    pub(super) fn find<const N: usize>(
        family: &[u8; 32],
        sectors: &[[bool; N]],
        budgets: &Budgets,
        orders: &HashMap<[bool; N], IntegralOrder<N>>,
    ) -> Option<Arc<IncrementalEnvelope<N>>> {
        with(|clock, entries| {
            entries.iter_mut().find_map(|entry| {
                let kept = entry.kept.downcast_ref::<Kept<N>>()?;
                (!kept.incremental
                    && &kept.family == family
                    && kept.sectors == sectors
                    && &kept.budgets == budgets
                    && same_orders(&kept.state, orders))
                    .then(|| {
                        entry.used = *clock;
                        Arc::clone(&kept.state)
                    })
            })
        })
    }

    /// Whether a kept box of `rows` rows and `pivots` pivots is too large for
    /// a call whose own box has `own` equations (E10, D0434): at least
    /// [`OVERSIZED`] times them, with at least `priced` pivots, the fewest of
    /// a box whose targets the F_p reconstruction may take
    /// (`reconstruct::kept_box_pivots`). Each of a reconstruction's passes
    /// forms what the targets need over the box the call gets, so a larger
    /// box costs it on every pass, against the one elimination of its own
    /// box it saves: D0434's family round 1 extended round 0's 1,249,275-row
    /// box (236 M formation work a pass, 671 s of F_p) where its own box of
    /// 458,120 equations (60 M a pass, 235 s) took 16 s to eliminate.
    pub(super) fn oversized(rows: usize, pivots: usize, own: u128, priced: usize) -> bool {
        pivots >= priced && rows as u128 >= OVERSIZED.saturating_mul(own)
    }

    /// Whether a call with the bound `call` in a sector may take a kept box
    /// holding `kept` there: within it, or at the same rank bound with at
    /// most [`RAISED_DOTS`] more dots.
    pub(super) fn takes(kept: (usize, usize), call: (usize, usize)) -> bool {
        (kept.0 <= call.0 && kept.1 <= call.1) || (kept.1 == call.1 && kept.0 <= call.0 + RAISED_DOTS)
    }

    /// The largest box (most rows) a call over `sectors` with the bounds
    /// `budgets` may extend, taken out with its sectors and bounds; none that
    /// another call still holds. Its sectors are among the call's, and in
    /// each its bound is one the call [`takes`]: within the call's, or at the
    /// same rank bound with up to [`RAISED_DOTS`] more dots, which the call
    /// then holds as its own. A box of a higher rank bound is never taken: it
    /// would raise the call's rank bound, and with it its seeds at every dot.
    /// A call holds the larger of its own bounds and the box's, and its
    /// widenings'; a `masters` check adds seeds without raising them (they
    /// stay outside the held bounds). So the bounds kept after a call are at
    /// most the call's own dots plus [`RAISED_DOTS`] plus what its widenings
    /// add (Review E3 L5), and a box is taken again only by a call within
    /// [`RAISED_DOTS`] of it: bounds do not creep from call to call.
    /// The box comes with the rank-first state it was kept with
    /// ([`RankFirst`]), if any. `admit` may refuse a box by its sectors,
    /// bounds, rows and pivots (one that would raise the call's box above
    /// `max_equations` or raise a rank bound, or one [`oversized`] for it,
    /// say); it runs outside the store's lock (Review E3 L4), largest box
    /// first, and a refused box stays kept.
    #[allow(clippy::type_complexity)]
    pub(super) fn take<const N: usize>(
        family: &[u8; 32],
        sectors: &[[bool; N]],
        budgets: &Budgets,
        orders: &HashMap<[bool; N], IntegralOrder<N>>,
        admit: impl Fn(&[[bool; N]], &Budgets, usize, usize) -> bool,
    ) -> Option<(IncrementalEnvelope<N>, Vec<[bool; N]>, Budgets, Option<RankFirst<N>>)> {
        let fits = |kept: &Kept<N>| {
            kept.sectors.iter().zip(&kept.budgets).all(|(sector, bound)| {
                sectors
                    .iter()
                    .position(|s| s == sector)
                    .is_some_and(|index| takes(*bound, budgets[index]))
            })
        };
        let free = |kept: &Kept<N>| Arc::strong_count(&kept.state) == 1;
        // The boxes the call may take by their family, sectors, bounds and
        // orders, largest first: the cheap tests, under the lock.
        let mut candidates: Vec<(usize, u64, Vec<[bool; N]>, Budgets, usize)> = with(|_, entries| {
            entries
                .iter()
                .filter_map(|entry| {
                    let kept = entry.kept.downcast_ref::<Kept<N>>()?;
                    (&kept.family == family && free(kept) && fits(kept) && same_orders(&kept.state, orders))
                        .then(|| (kept.state.rows, entry.id, kept.sectors.clone(), kept.budgets.clone(), kept.state.table.count))
                })
                .collect()
        });
        candidates.sort_by(|a, b| b.0.cmp(&a.0).then(b.1.cmp(&a.1)));
        for (rows, id, old_sectors, old_budgets, pivots) in candidates {
            if !admit(&old_sectors, &old_budgets, rows, pivots) {
                continue;
            }
            // Taken if no other call took it meanwhile.
            let taken = with(|_, entries| {
                let index = entries.iter().position(|entry| {
                    entry.id == id && entry.kept.downcast_ref::<Kept<N>>().is_some_and(free)
                })?;
                Some(entries.swap_remove(index))
            });
            let Some(entry) = taken else { continue };
            let kept = entry.kept.downcast::<Kept<N>>().ok()?;
            let rank_first = entry.rank_first.and_then(|(state, _)| state.downcast::<RankFirst<N>>().ok()).map(|r| *r);
            let Kept {
                state,
                sectors,
                budgets,
                ..
            } = *kept;
            return Arc::try_unwrap(state).ok().map(|state| (state, sectors, budgets, rank_first));
        }
        None
    }

    /// Keep a box, with the rank-first state of its `masters` check if
    /// both fit under `cap` (else the box alone), in one entry; past the
    /// bounds (at most 16 entries and `cap` bytes) rank-first states go
    /// first, then whole entries, least recently used first ([`trim`]).
    pub(super) fn store<const N: usize>(
        family: [u8; 32],
        sectors: Vec<[bool; N]>,
        budgets: Budgets,
        incremental: bool,
        state: Arc<IncrementalEnvelope<N>>,
        rank_first: Option<RankFirst<N>>,
        cap: usize,
    ) {
        assert!(!state.rank_first, "a rank-first state is kept only beside its box");
        assert!(rank_first.as_ref().is_none_or(|r| r.state.rank_first), "only a rank-first state is kept beside a box");
        #[cfg(test)]
        STORED.with_borrow_mut(|stored| {
            for state in std::iter::once(&*state).chain(rank_first.as_ref().map(|r| &r.state)) {
                stored.push(Stored {
                    seed_rank: state.seeds.iter().map(|s| super::weight(s).2).max().unwrap_or(0),
                    held_rank: budgets.iter().map(|b| b.1).max().unwrap_or(0),
                    held_dots: budgets.iter().map(|b| b.0).max().unwrap_or(0),
                    seeds: state.seeds.len(),
                    distinct: state.seeds.iter().collect::<std::collections::HashSet<_>>().len(),
                    rank_first: state.rank_first,
                });
            }
        });
        let bytes = state.bytes();
        if bytes > cap {
            return;
        }
        let rank_first = rank_first.map(|r| (r.state.bytes(), r)).filter(|(more, _)| bytes.saturating_add(*more) <= cap);
        with(|clock, entries| {
            entries.push(Entry {
                id: *clock,
                used: *clock,
                bytes,
                kept: Box::new(Kept {
                    family,
                    sectors,
                    budgets,
                    incremental,
                    state,
                }),
                rank_first: rank_first.map(|(more, r)| (Box::new(r) as Box<dyn Any + Send + Sync>, more)),
            });
            trim(entries, cap);
        });
    }

    /// Bring the entries within the bounds: while they hold more than `cap`
    /// bytes, drop the rank-first states beside the boxes, least recently
    /// used first, before any box (Review E3 M1: one large rank-first state
    /// would otherwise push up to 15 boxes of other fit parts out); then
    /// drop the least recently used entries while there are more than
    /// [`KEPT_ENTRIES`] or they still hold more than `cap` bytes.
    fn trim(entries: &mut Vec<Entry>, cap: usize) {
        let mut held: usize = entries.iter().map(Entry::held).sum();
        while held > cap {
            let Some(oldest) = (0..entries.len()).filter(|&i| entries[i].rank_first.is_some()).min_by_key(|&i| entries[i].used)
            else {
                break;
            };
            held -= entries[oldest].rank_first.take().expect("a rank-first state").1;
        }
        while entries.len() > KEPT_ENTRIES || held > cap {
            let oldest = (0..entries.len()).min_by_key(|&i| entries[i].used).expect("an entry");
            held -= entries.swap_remove(oldest).held();
        }
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn kept_boxes_are_bounded_by_count_and_bytes_least_recent_first() {
            let entry = |used: u64, bytes: usize| Entry {
                id: used,
                used,
                bytes,
                kept: Box::new(()),
                rank_first: None,
            };
            let mut entries: Vec<Entry> = (0..20).map(|i| entry(i, 1)).collect();
            trim(&mut entries, usize::MAX);
            assert_eq!(entries.len(), KEPT_ENTRIES);
            assert!(entries.iter().all(|e| e.used >= 4));
            let mut entries = vec![entry(5, 400), entry(2, 300), entry(9, 500)];
            trim(&mut entries, 900);
            let mut left: Vec<u64> = entries.iter().map(|e| e.used).collect();
            left.sort_unstable();
            assert_eq!(left, vec![5, 9]);
            trim(&mut entries, 100);
            assert!(entries.is_empty());
        }

        /// Review E3 M1: past the byte bound, the rank-first states beside
        /// the boxes go first, least recently used first, and whole entries
        /// only when the boxes alone are still above it: one large
        /// rank-first state no longer pushes the other boxes out.
        #[test]
        fn rank_first_states_leave_the_store_before_any_box() {
            let entry = |used: u64, bytes: usize, rank_first: Option<usize>| Entry {
                id: used,
                used,
                bytes,
                kept: Box::new(()),
                rank_first: rank_first.map(|more| (Box::new(()) as Box<dyn Any + Send + Sync>, more)),
            };
            let state = |entries: &[Entry]| {
                let mut left: Vec<(u64, Option<usize>)> =
                    entries.iter().map(|e| (e.used, e.rank_first.as_ref().map(|r| r.1))).collect();
                left.sort_unstable();
                left
            };
            // Fifteen boxes of 10 bytes, then one with a 400-byte rank-first
            // state: 560 bytes. Within 600 everything stays; within 200 the
            // rank-first state goes and all 16 boxes stay (evicting whole
            // entries least recently used first emptied the store).
            let mut entries: Vec<Entry> = (0..15).map(|i| entry(i, 10, None)).collect();
            entries.push(entry(15, 10, Some(400)));
            trim(&mut entries, 600);
            assert_eq!(state(&entries).len(), 16);
            assert_eq!(state(&entries)[15], (15, Some(400)));
            trim(&mut entries, 200);
            assert_eq!(state(&entries), (0..16).map(|i| (i, None)).collect::<Vec<_>>());
            // The oldest rank-first state goes first; the newer one stays
            // once the bytes fit, and every box stays.
            let mut entries = vec![entry(1, 100, Some(300)), entry(2, 100, Some(300)), entry(3, 100, None)];
            trim(&mut entries, 700);
            assert_eq!(state(&entries), vec![(1, None), (2, Some(300)), (3, None)]);
            // With every rank-first state gone, whole boxes go, oldest first.
            trim(&mut entries, 250);
            assert_eq!(state(&entries), vec![(2, None), (3, None)]);
            // Past the entry count, whole entries go, rank-first or not.
            let mut entries: Vec<Entry> = (0..17).map(|i| entry(i, 1, Some(1))).collect();
            trim(&mut entries, usize::MAX);
            assert_eq!(state(&entries), (1..17).map(|i| (i, Some(1))).collect::<Vec<_>>());
        }

        #[test]
        fn the_cap_is_half_a_set_budget_and_at_most_one_gibibyte() {
            use crate::{MemoryBudget, MemoryBudgetSource as Source};
            let budget = |bytes, source| Some(MemoryBudget { bytes, source });
            assert_eq!(cap(None), KEPT_BYTES);
            assert_eq!(cap(budget(crate::governor::DEFAULT_BUDGET, Source::Default)), KEPT_BYTES);
            assert_eq!(cap(budget(0, Source::Request)), KEPT_BYTES);
            assert_eq!(cap(budget(5 << 30, Source::Environment)), KEPT_BYTES);
            assert_eq!(cap(budget(1 << 30, Source::Request)), 512 << 20);
        }
    }

    /// Drop every kept box (the fit's table of graphs shed memory). A box
    /// another call holds lives on until that call drops it.
    pub(crate) fn shed() {
        with(|_, entries| entries.clear());
    }
}

/// One family's identity for kept boxes: its source rows (with their
/// coefficients at this call's parameters) and zero sectors. The rows'
/// debug form is streamed into the hash, never built as one string.
fn fingerprint<const N: usize>(sources: &SourceSystem<N>, zero: &[[bool; N]]) -> [u8; 32] {
    use std::io::Write as _;
    let mut zero = zero.to_vec();
    zero.sort_unstable();
    let mut hasher = blake3::Hasher::new();
    // Writing to a hasher cannot fail.
    let _ = write!(hasher, "envelope-box-v1:{sources:?}:{zero:?}");
    *hasher.finalize().as_bytes()
}

// ---------------------------------------------------------------------------
// The bounded closure.

/// A fixed pseudo-random point of every parameter; the index variables take
/// each seed's values.
fn point<const N: usize>(sources: &SourceSystem<N>) -> Vec<u64> {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    (0..sources.coefficient_variables().len())
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % P
        })
        .collect()
}

/// What an envelope runs with: cancellation, its workers, the fit's memory
/// governor and the byte bound of the boxes kept between calls.
pub(super) struct Runtime<'a> {
    pub check: &'a (dyn Fn() -> Result<()> + Sync),
    pub parallel: Parallel<'a>,
    /// Threads `parallel` runs on.
    pub workers: usize,
    pub govern: Govern<'a>,
    /// The fit's explicit memory budget in bytes (0: none), which bounds
    /// the reconstruction of target rules ([`reconstruct`]).
    pub memory_budget: usize,
    /// See [`kept::cap`].
    pub kept_bytes: usize,
}

/// `per_sector`: the bounds of each sector, the most dots and the most rank
/// of the `targets` in it or in a sector above it, plus `margins` (the
/// options' `dots` and `rank`), raised through the symmetry `routes`
/// ([`propagate`]). A sector's rows reach its subsectors with as many dots
/// and as much rank as its own seeds, so a subsector needs the bounds of
/// every target above it, but no more: the bounds of every target (as
/// without `per_sector`) give the subsectors of low targets the rank of the
/// highest (`D2603::part0`: 348,875 equations, 253,725 per sector). A sector
/// below no target (a representative's subsector) has the margins alone
/// until its routes raise it.
fn tight_budgets<const N: usize>(
    sectors: &[[bool; N]],
    targets: &[[i16; N]],
    margins: (usize, usize),
    routes: Option<&Routes<'_, N>>,
) -> Budgets {
    let mut by_sector: HashMap<[bool; N], (usize, usize)> = HashMap::new();
    for target in targets {
        let (_, dots, rank) = weight(target);
        let bound = by_sector.entry(target.map(|n| n > 0)).or_default();
        *bound = (bound.0.max(dots), bound.1.max(rank));
    }
    let mut budgets: Budgets = sectors
        .iter()
        .map(|sector| {
            let (dots, rank) = by_sector
                .iter()
                .filter(|(top, _)| (0..N).all(|a| !sector[a] || top[a]))
                .fold((0, 0), |(d, r), (_, &(dots, rank))| (d.max(dots), r.max(rank)));
            (dots + margins.0, rank + margins.1)
        })
        .collect();
    if let Some(routes) = routes {
        propagate(sectors, &mut budgets, &routes.representative);
    }
    budgets
}

/// A `per_sector` box before its `masters` check: its leaves, its bounds and
/// how many of its leaves lie outside it.
struct PreCheck<const N: usize> {
    leaves: Vec<[i16; N]>,
    budgets: Budgets,
    outside: usize,
}

/// The targets a `per_sector` box keeps and the top-rank outliers it leaves
/// to the level loop ([`rank_outliers`]).
struct Outliers<const N: usize> {
    kept: Vec<[i16; N]>,
    left: Vec<[i16; N]>,
    /// The equations of the box of every target, of the kept ones, and of
    /// the left ones alone (a box of their own).
    full: u128,
    equations: u128,
    alone: u128,
}

/// The targets of the highest ranks that a `per_sector` box leaves to the
/// level loop, if any: a box takes the bounds of the targets above each
/// sector ([`tight_budgets`]), so a few targets of a rank above the others
/// raise every sector below them to it (`D0434::part0`: 1 rank-4 target of
/// 711 makes 724,325 equations, which the others need 264,200 of, and an
/// exact replay that does not fit in memory). Tier by tier from the top
/// rank (while it is at least 2), the tier is left if it and the tiers
/// left before are a small minority of the targets (`outlier_targets`, or
/// `outlier_per_mille` of them if that is more), some target remains, and
/// the box without it either fits `max_equations` where the box with it
/// does not, or has at most half the equations of a box of at least
/// `outlier_equations` (an elimination of minutes on 16 cores, and an exact
/// replay several times that); see [`EnvelopeOptions::outlier_targets`].
/// `equations` counts the box of some targets. The level loop reduces a
/// left target as without an envelope: a sector holding one keeps its
/// parametric search ([`super::parametric_skips`]).
fn rank_outliers<const N: usize>(
    targets: &[[i16; N]],
    equations: &dyn Fn(&[[i16; N]]) -> u128,
    options: &EnvelopeOptions,
) -> Option<Outliers<N>> {
    let max_equations = options.max_equations as u128;
    let few = options.outlier_targets.max(targets.len().saturating_mul(options.outlier_per_mille) / 1000);
    let full = equations(targets);
    let mut kept = targets.to_vec();
    let mut left = Vec::new();
    let mut current = full;
    loop {
        let top = kept.iter().map(|t| weight(t).2).max().unwrap_or(0);
        if top < 2 {
            break;
        }
        let (tier, rest): (Vec<[i16; N]>, Vec<[i16; N]>) = kept.iter().partition(|t| weight(t).2 == top);
        if rest.is_empty() || left.len() + tier.len() > few {
            break;
        }
        let smaller = equations(&rest);
        let halves = current >= options.outlier_equations as u128 && smaller.saturating_mul(2) <= current;
        let fits = current > max_equations && smaller <= max_equations;
        if !(halves || fits) {
            break;
        }
        left.extend(tier);
        kept = rest;
        current = smaller;
    }
    (!left.is_empty()).then(|| Outliers {
        alone: equations(&left),
        kept,
        left,
        full,
        equations: current,
    })
}

/// E7.4: the seeds that reduce the rank outliers `left` over an extension of
/// a box whose state holds the bounds `held`, by the outliers' own
/// rectangles. In each seeded sector below an outlier's (as [`tight_budgets`]
/// bounds it), or representing a routed sector below it, the numerators of
/// rank above the sector's held rank up to the outlier's, each slot within
/// the outlier's power there and at least one, `widen` more, and the dots
/// the sector holds; the union over the outliers, in order, without the
/// seeds `have`; and whether every outlier's rectangle holds its whole rank
/// (every slot within `rank`: no wider rectangle adds a seed). A box at the
/// outlier's rank everywhere (E6b's Option B) takes every numerator of its
/// rank in every sector: on `D0434::part0` 15 of rank 4 over its three
/// irreducible numerators for one target `[1 x 12, 0, -4, 0]`, whose
/// rectangle `(1, 4, 1)` holds 4 of them: 718,631 rows and a 75-depth
/// formation of 706,437, 49.6 s an F_p pass and 21.1 GB.
fn rectangle_seeds<const N: usize>(
    sectors: &[[bool; N]],
    seeded: &[bool],
    held: &[(usize, usize)],
    left: &[[i16; N]],
    routes: Option<&Routes<'_, N>>,
    widen: usize,
    have: &HashSet<&[i16; N]>,
) -> (Vec<[i16; N]>, bool) {
    fn bounded(caps: &[usize], low: usize, high: usize, out: &mut Vec<Vec<u8>>) {
        fn go(slot: usize, total: usize, caps: &[usize], low: usize, high: usize, current: &mut Vec<u8>, out: &mut Vec<Vec<u8>>) {
            if slot == current.len() {
                if total >= low {
                    out.push(current.clone());
                }
                return;
            }
            for k in 0..=caps[slot].min(high - total) {
                current[slot] = k as u8;
                go(slot + 1, total + k, caps, low, high, current, out);
            }
            current[slot] = 0;
        }
        let mut current = vec![0u8; caps.len()];
        go(0, 0, caps, low, high, &mut current, out);
    }
    fn compositions(slots: usize, total: usize, out: &mut Vec<Vec<u8>>) {
        bounded(&vec![total; slots], 0, total, out);
    }
    let mut seen: HashSet<[i16; N]> = HashSet::new();
    let mut out = Vec::new();
    let mut whole = true;
    for t in left {
        let top = t.map(|n| n > 0);
        let below = |sector: &[bool; N]| (0..N).all(|a| !sector[a] || top[a]);
        // The representatives of the routed sectors below it, whose
        // integrals its rows reach through their routes.
        let represented: HashSet<[bool; N]> = routes
            .map(|r| r.representative.iter().filter(|(routed, _)| below(routed)).map(|(_, &rep)| rep).collect())
            .unwrap_or_default();
        let (_, outlier_dots, rank) = weight(t);
        // The outlier's rectangle: its own numerator power on each slot, at
        // least one, and `widen` more.
        let cap: [usize; N] = std::array::from_fn(|a| usize::from((-t[a]).max(1).unsigned_abs()) + widen);
        whole &= cap.iter().all(|&c| c >= rank);
        for (index, sector) in sectors.iter().enumerate() {
            if !seeded[index] || !(below(sector) || represented.contains(sector)) {
                continue;
            }
            let (dots, held_rank) = held[index];
            let target_dots = dots.max(outlier_dots);
            if held_rank >= rank && dots >= target_dots {
                continue;
            }
            let on: Vec<usize> = (0..N).filter(|&a| sector[a]).collect();
            let off: Vec<usize> = (0..N).filter(|&a| !sector[a]).collect();
            let caps: Vec<usize> = off.iter().map(|&a| cap[a]).collect();
            let mut emit_layer = |d_list: &[Vec<u8>], r_list: &[Vec<u8>]| {
                for d in d_list {
                    for r in r_list {
                        let mut powers = [0i16; N];
                        for (i, &a) in on.iter().enumerate() {
                            powers[a] = 1 + i16::from(d[i]);
                        }
                        for (i, &a) in off.iter().enumerate() {
                            powers[a] = -i16::from(r[i]);
                        }
                        if !have.contains(&powers) && seen.insert(powers) {
                            out.push(powers);
                        }
                    }
                }
            };
            if held_rank < rank {
                let (mut d, mut r) = (Vec::new(), Vec::new());
                compositions(on.len(), dots, &mut d);
                bounded(&caps, held_rank + 1, rank, &mut r);
                emit_layer(&d, &r);
            }
            if target_dots > dots {
                // Dotted rank outliers may carry more dots than the kept
                // targets of `sector`; seed the missing dot layers inside
                // the outlier's numerator rectangle so the outlier can lead
                // a pivot instead of falling back to the level loop.
                let (mut d, mut r) = (Vec::new(), Vec::new());
                bounded(&vec![target_dots; on.len()], dots + 1, target_dots, &mut d);
                bounded(&caps, 0, rank, &mut r);
                emit_layer(&d, &r);
            }
        }
    }
    (out, whole)
}

/// The rules a box's extension gives the rank outliers it left
/// ([`reduce_outliers`]).
struct OutlierRules<const N: usize> {
    /// The outliers that lead a pivot of the extended box, which these rules
    /// reduce.
    reached: Vec<[i16; N]>,
    rules: Vec<RawRule<N>>,
    guard_bases: Vec<CoefficientPolynomial>,
    rule_guards: Vec<Vec<u32>>,
    /// The reached outliers' leaves with a nonzero coefficient.
    leaves: Vec<[i16; N]>,
    note: String,
}

/// E7.4: the rank outliers a `per_sector` box left ([`rank_outliers`]),
/// reduced over an extension of that box's own eliminated `state` by their
/// own rectangles ([`rectangle_seeds`]; `held` the bounds the state holds),
/// after the box's rules are made, instead of the level loop's search of
/// their sectors (D0434's outlier there handed 311 tail integrals to 11
/// lines, whose rules' right-hand sides held 22,721 integrals at 10 lines,
/// searches of formations over 65 depths and more, which never finished).
/// Their rules come from the F_p reconstruction or the exact replay of their
/// own structural pivots ([`reconstruct::exact_or_reconstructed`], which
/// declines rather than start an exact replay that would not fit in
/// memory). The caller undoes the extension whatever its outcome
/// ([`IncrementalEnvelope::rollback`]), so that the box kept for later calls
/// holds none of its rows, and keeps the box's own rules either way. `Err`
/// declines: the outliers then go to the level loop as before. Declines
/// when the extended box would exceed `max_equations` or no outlier leads a
/// pivot.
#[allow(clippy::too_many_arguments)]
fn reduce_outliers<const N: usize>(
    cx: &Context<'_, N>,
    state: &mut IncrementalEnvelope<N>,
    held: &[(usize, usize)],
    left: &[[i16; N]],
    sectors: &[[bool; N]],
    seeded: &[bool],
    routes: Option<&Routes<'_, N>>,
    max_equations: usize,
    memory_budget: usize,
) -> Result<std::result::Result<OutlierRules<N>, String>> {
    let started = Instant::now();
    let templates = cx.rows.templates.len();
    let wanted: Vec<[i16; N]> = left
        .iter()
        .filter(|t| routes.is_some_and(|r| r.representative.contains_key(&t.map(|n| n > 0))))
        .copied()
        .collect();
    // The rectangles, widened by a slot at a time while an outlier leads no
    // pivot of the extended box (the numerators of its rank outside its
    // rectangle may lead the rows that would reduce it), up to its whole
    // rank (Option B's box) or `max_equations`.
    let (mut count, mut widen) = (0usize, 0usize);
    let mut sectors_seeded: HashSet<[bool; N]> = HashSet::new();
    let (reached, equations) = loop {
        let have: HashSet<&[i16; N]> = state.seeds.iter().collect();
        let (extra, whole) = rectangle_seeds(sectors, seeded, held, left, routes, widen, &have);
        drop(have);
        let new = extra.len();
        let equations = (state.seeds.len() + new) * templates;
        if equations > max_equations {
            return Ok(Err(format!(
                "the extended box would have {equations} equations ({} new seeds, the rectangles widened by {widen}), above max_equations = {max_equations}",
                count + new
            )));
        }
        count += new;
        sectors_seeded.extend(extra.iter().map(|s| s.map(|n| n > 0)));
        let (rows, unknowns) = (state.rows, state.unknowns());
        let round = Instant::now();
        if let Err(reason) = state.extend(cx, extra, &wanted)? {
            return Ok(Err(reason));
        }
        (cx.stage)(format!(
            "envelope: the outliers' rectangles{}: {new} seeds in {} sectors, {equations} equations; {} -> {} rows over {} -> {} unknowns, eliminated in {:.1} s",
            if widen > 0 { format!(" widened by {widen}") } else { String::new() },
            sectors_seeded.len(),
            rows,
            state.rows,
            unknowns,
            state.unknowns(),
            round.elapsed().as_secs_f64()
        ))?;
        if outlier_fault() {
            return Ok(Err(format!("a test fault after {count} new seeds")));
        }
        let reached: Vec<[i16; N]> = left
            .iter()
            .filter(|t| state.ids.get(*t).is_some_and(|&lead| state.table.has(lead)))
            .copied()
            .collect();
        if reached.len() == left.len() || whole {
            break (reached, equations);
        }
        widen += 1;
    };
    let eliminated = started.elapsed();
    if reached.is_empty() {
        return Ok(Err(format!(
            "no outlier leads a pivot of the extended box ({count} new seeds, {equations} equations, the rectangles widened by {widen})"
        )));
    }
    let structural = state.structural(&reached);
    let formation = match state.formation(cx, &structural)? {
        Ok(formation) => formation,
        Err(reason) => return Ok(Err(format!("its formation declined ({reason})"))),
    };
    let Replayed {
        pivots,
        guard_bases,
        rows,
        depths,
        reconstructed,
        ..
    } = match reconstruct::exact_or_reconstructed(cx, state, &formation, &structural, &reached, memory_budget)? {
        Ok(replayed) => replayed,
        Err(reason) => return Ok(Err(reason)),
    };
    let mut rules = Vec::with_capacity(pivots.len());
    let mut rule_guards = Vec::with_capacity(pivots.len());
    for (lead, (row, guards)) in pivots {
        rules.push(RawRule {
            target: state.keys[lead as usize],
            rhs: row.into_iter().skip(1).map(|(id, c)| (state.keys[id as usize], -c)).collect(),
        });
        rule_guards.push(guards);
    }
    let mut leaves: BTreeSet<u32> = BTreeSet::new();
    let mut acc = Accumulator::new(state.unknowns());
    for target in &reached {
        leaves.extend(state.expand(&mut acc, state.ids[target]).into_iter().map(|e| e.0));
    }
    let leaves: Vec<[i16; N]> = leaves.iter().map(|&l| state.keys[l as usize]).collect();
    let note = format!(
        "{} of {} outliers reduced over an extension of the box by their rectangles ({count} seeds, widened by {widen}, {equations} equations, {} rows; elimination {:.1} s), {} rules {} ({rows} rows, {depths} depths), {} leaves, {:.1} s in all",
        reached.len(),
        left.len(),
        state.rows,
        eliminated.as_secs_f64(),
        rules.len(),
        match &reconstructed {
            Some(how) => format!("by F_p reconstruction ({how})"),
            None => "from exact rows".to_string(),
        },
        leaves.len(),
        started.elapsed().as_secs_f64()
    );
    Ok(Ok(OutlierRules {
        reached,
        rules,
        guard_bases,
        rule_guards,
        leaves,
        note,
    }))
}

/// The rules of a box with `found` rules (their guards over their own guard
/// bases) added: a pivot of the box's own rules keeps its rule (both
/// exact). Sorted by target, as the box's are.
#[allow(clippy::type_complexity)]
fn merge_rules<const N: usize>(
    (rules, rule_guards, guard_bases): (&mut Vec<RawRule<N>>, &mut Vec<Vec<u32>>, &mut Vec<CoefficientPolynomial>),
    (found, found_guards, found_bases): (Vec<RawRule<N>>, Vec<Vec<u32>>, Vec<CoefficientPolynomial>),
    orders: &HashMap<[bool; N], IntegralOrder<N>>,
) {
    let have: HashSet<[i16; N]> = rules.iter().map(|r| r.target).collect();
    let offset = guard_bases.len() as u32;
    guard_bases.extend(found_bases);
    let mut keyed: Vec<(RawRule<N>, Vec<u32>)> = rules.drain(..).zip(rule_guards.drain(..)).collect();
    for (rule, guards) in found.into_iter().zip(found_guards) {
        if !have.contains(&rule.target) {
            keyed.push((rule, guards.into_iter().map(|g| g + offset).collect()));
        }
    }
    keyed.sort_unstable_by_key(|(r, _)| r.target);
    (*rules, *rule_guards) = keyed.into_iter().unzip();
    #[cfg(test)]
    RULES.with_borrow_mut(|record| {
        for rule in rules.iter().filter(|r| !have.contains(&r.target)) {
            let lhs = (rule.target, NativeIntegral::numeric(rule.target).expect("a concrete target"));
            let descends = rule.rhs.iter().all(|(p, _)| {
                let rhs = (*p, NativeIntegral::numeric(*p).expect("a concrete integral"));
                compare(orders, false, &lhs, &rhs) == Ordering::Less
            });
            record.push((rule.target.to_vec(), rule.rhs.iter().map(|(p, _)| p.to_vec()).collect(), descends));
        }
    });
    #[cfg(not(test))]
    let _ = orders;
}

/// E11 (Fix 2): the leaves a settlement round takes when the rectangles of
/// all of `leaves` together would not fit ([`settle_outlier_leaves`]):
/// cheapest first by what each one's rectangle `alone` adds (ties in the
/// leaves' order), the longest such prefix whose rectangles `together`
/// (seeded at once, with their overlaps) `fit`, with what they add. Their
/// union only grows with the prefix, so the scan stops at the first prefix
/// that does not fit. `None` when not even the cheapest leaf's fits.
fn cheapest_first<L: Copy + Ord, T>(
    leaves: &[L],
    alone: &dyn Fn(L) -> usize,
    together: &dyn Fn(&[L]) -> T,
    fit: &dyn Fn(&T) -> bool,
) -> Option<(Vec<L>, T)> {
    let mut order: Vec<(usize, L)> = leaves.iter().map(|&leaf| (alone(leaf), leaf)).collect();
    order.sort_unstable();
    let mut best = None;
    for k in 1..=order.len() {
        let prefix: Vec<L> = order[..k].iter().map(|&(_, leaf)| leaf).collect();
        let added = together(&prefix);
        if !fit(&added) {
            break;
        }
        best = Some((prefix, added));
    }
    best
}

/// The rounds of own-rank leaf rectangles that settle a rank outlier's
/// leaves inside its box ([`settle_outlier_leaves`]), as the box's own leaf
/// rectangles widen it at most `widenings` times.
const SETTLE_ROUNDS: usize = 3;

/// The rules [`settle_outlier_leaves`] gives the rank outliers' leaves it
/// settles inside the box.
struct Settled<const N: usize> {
    /// The rules of the outliers' leaves they reduce, and of the pivots
    /// their rows reduce on the way.
    rules: Vec<RawRule<N>>,
    guard_bases: Vec<CoefficientPolynomial>,
    rule_guards: Vec<Vec<u32>>,
    /// The leaves of the outliers' leaves (those not reduced among them)
    /// with a nonzero coefficient at the modular point.
    leaves: Vec<[i16; N]>,
    /// Leaves of these that are not the box's and that their rectangles
    /// checked one dot beyond, at their own rank (with `masters`): kept as
    /// masters as the box's leaf rectangles keep theirs.
    checked: HashSet<[i16; N]>,
    /// The box's leaves whose columns are pivots of the extended box: its
    /// rows reduce them, so none is a presumed master, whether the rules
    /// come from the F_p reconstruction (which gives rules for the reduced
    /// leaves only) or the exact replay (which gives every structural
    /// pivot's on the way) (Review E7 M2).
    pivoted: HashSet<[i16; N]>,
    note: String,
}

/// The leaves of the rank outliers' rules ([`reduce_outliers`]) that are
/// not the box's (`known`), lie outside the box or on its face (`judge`, the
/// bounds its own leaves are judged by) at most at its rank (`max_rank`) in
/// a seeded sector (`goal`), settled inside the box (`state`, the outliers'
/// extension undone) as the box's own leaves are: by own-rank leaf
/// rectangles ([`leaf_rectangles`]) seeded beside the bounds it holds
/// (`held`), for up to [`SETTLE_ROUNDS`] rounds while the leaves going to
/// the level loop get fewer, each round's leaves outside the box or on its
/// face, not checked, rectangles of their own in the next. A round whose
/// rectangles together would exceed `max_equations` takes its leaves
/// cheapest first, as many as fit ([`cheapest_first`], E11), and leaves the
/// others open (before E11 it gave up the round). The leaves the
/// rectangles reduce get their rules from the F_p reconstruction or the
/// exact replay of their structural pivots in the extended box
/// ([`reconstruct::exact_or_reconstructed`]); the leaves still outside, not
/// checked, go to the level loop, as before. On `D0434::part0` the outlier
/// `[1 x 12, 0, -4, 0]` reached 21 leaves that are not the box's, 20 of them
/// with a dot on 8 and 9 lines: the level loop's sector searches reduced
/// them onto 109 integrals of 8 lines, 1,007 of 7 and 5,446 visited, with
/// exact rows over 70 to 129 depths that never finished (E7a). The caller
/// undoes the rectangles whatever the outcome
/// ([`IncrementalEnvelope::rollback`]), so that the box kept for later calls
/// holds none of their rows. `Err` says why nothing was settled: no round
/// was taken, or the rules' formation or replay declined.
#[allow(clippy::too_many_arguments)]
fn settle_outlier_leaves<const N: usize>(
    cx: &Context<'_, N>,
    state: &mut IncrementalEnvelope<N>,
    sectors: &[[bool; N]],
    judge: &Budgets,
    held: &Budgets,
    index_of: &HashMap<[bool; N], usize>,
    seeded: &[bool],
    routes: Option<&Routes<'_, N>>,
    goal: &[[i16; N]],
    known: &HashSet<[i16; N]>,
    wanted: &[[i16; N]],
    max_rank: usize,
    max_equations: usize,
    masters: bool,
    memory_budget: usize,
) -> Result<std::result::Result<Settled<N>, String>> {
    let started = Instant::now();
    let max_equations = settle_equations(max_equations);
    let templates = cx.rows.templates.len();
    let sector_of = |p: &[i16; N]| index_of[&p.map(|n| n > 0)];
    let routed = |p: &[i16; N]| !seeded[sector_of(p)];
    // What a leaf rectangle settles: outside the box or on its face, at most
    // the box's rank, in a seeded sector.
    let open = |p: &[i16; N]| {
        let (_, dots, rank) = weight(p);
        let (d, r) = judge[sector_of(p)];
        !routed(p) && rank <= max_rank && (dots > d || rank > r || (d > 0 && dots == d) || (r > 0 && rank == r))
    };
    let previous: Vec<Option<(usize, usize)>> = held.iter().map(|b| Some(*b)).collect();
    // The leaves the rectangles are seeded for, growing round by round.
    let mut seeded_for: BTreeSet<[i16; N]> = goal.iter().copied().filter(|p| open(p)).collect();
    // The goal's leaves so far, those checked by their rectangles, and how
    // many of them would go to the level loop.
    let mut now: BTreeSet<[i16; N]> = goal.iter().copied().collect();
    let mut checked: HashSet<[i16; N]> = HashSet::new();
    let mut level = now.iter().filter(|p| !known.contains(*p)).count();
    let mut notes: Vec<String> = Vec::new();
    let (mut taken, mut added) = (0usize, 0usize);
    for round in 1..=SETTLE_ROUNDS {
        if seeded_for.is_empty() {
            break;
        }
        // The rectangles of some leaves and the seeds they add beside the
        // bounds held and the state's seeds.
        let have: HashSet<&[i16; N]> = state.seeds.iter().collect();
        let rectangles_of = |leaves: &[[i16; N]]| -> (Vec<Option<(usize, usize)>>, Vec<[i16; N]>) {
            let rectangles = leaf_rectangles(sectors, judge, index_of, leaves.iter(), routes);
            let bounds: Budgets = rectangles.iter().zip(held).map(|(r, b)| r.unwrap_or(*b)).collect();
            let extra: Vec<[i16; N]> = seeds(sectors, &bounds, Some(&previous), seeded)
                .into_iter()
                .filter(|s| !have.contains(s))
                .collect();
            (rectangles, extra)
        };
        let fits = |count: usize| (state.seeds.len() + count) * templates <= max_equations;
        let all: Vec<[i16; N]> = seeded_for.iter().copied().collect();
        let (mut rectangles, mut extra) = rectangles_of(&all);
        // E11 (Fix 2): when the rectangles of every leaf together exceed
        // `max_equations`, the round takes the leaves cheapest first, as
        // many as fit ([`cheapest_first`]), and leaves the others open,
        // instead of dropping the whole round: a later round, taken only
        // when this one seeds new leaves, tries them again (they stay in
        // `seeded_for`); otherwise they go to the level loop. D2096 (Diag
        // E11): its 20 rank-3 outliers reached 39 leaves that are not the
        // box's, whose 38 settle rectangles needed 898,521 seeds (22.9 M
        // equations) together; cheapest first, 26 of them fit in 56,101
        // seeds (1,825,600 equations with the box). In the E11 run, 24 of
        // the 38 took 78,460 seeds (2,384,575 equations): 23 reduced, 38
        // -> 14 leaves for the level loop, and no second round (the 14 are
        // all leaves it left open). A leaf the round takes is judged as
        // before, and a leaf it leaves open is checked only if the
        // rectangles taken hold its own.
        let mut partial = String::new();
        if !extra.is_empty() && !fits(extra.len()) {
            let union = (extra.len(), (state.seeds.len() + extra.len()) * templates);
            let taken = cheapest_first(&all, &|leaf| rectangles_of(&[leaf]).1.len(), &|leaves| rectangles_of(leaves), &|(_, extra)| {
                fits(extra.len())
            });
            let Some((leaves, (some_rectangles, some_extra))) = taken else {
                notes.push(format!(
                    "round {round}: {} seeds in {} sectors, {} equations, above max_equations = {max_equations}, as is each of its {} leaves' rectangles alone",
                    union.0,
                    rectangles.iter().filter(|r| r.is_some()).count(),
                    union.1,
                    all.len()
                ));
                break;
            };
            partial = format!(
                "cheapest first, the rectangles of {} of {} leaves (all {}: {} seeds, {} equations, above max_equations = {max_equations}), ",
                leaves.len(),
                all.len(),
                all.len(),
                union.0,
                union.1
            );
            (rectangles, extra) = (some_rectangles, some_extra);
        }
        drop(have);
        if extra.is_empty() {
            notes.push(format!("round {round}: {partial}no new seeds"));
            break;
        }
        let count = extra.len();
        let grown = rectangles.iter().filter(|r| r.is_some()).count();
        let equations = (state.seeds.len() + count) * templates;
        if equations > max_equations {
            notes.push(format!(
                "round {round}: {count} seeds in {grown} sectors, {equations} equations, above max_equations = {max_equations}"
            ));
            break;
        }
        let mark = state.mark();
        let begun = Instant::now();
        if let Err(reason) = state.extend(cx, extra, wanted)? {
            state.rollback(mark);
            notes.push(format!("round {round}: {count} seeds in {grown} sectors declined ({reason})"));
            break;
        }
        // The goal's leaves in the extended box (a goal leaf no row
        // reaches is its own).
        let mut acc = Accumulator::new(state.unknowns());
        let mut after: BTreeSet<[i16; N]> = BTreeSet::new();
        for g in goal {
            match state.ids.get(g) {
                Some(&id) => after.extend(state.expand(&mut acc, id).into_iter().map(|(l, _)| state.keys[l as usize])),
                None => {
                    after.insert(*g);
                }
            }
        }
        // Checked: a leaf before this round's rectangles (or checked by an
        // earlier one) that is still a leaf, inside its sector's rectangle
        // and off its faces: one dot beyond it at its own rank holds no row
        // that reduces it (as the box's leaf rectangles check theirs).
        let here: HashSet<[i16; N]> = if masters {
            after
                .iter()
                .filter(|p| !known.contains(*p) && !routed(p))
                .filter(|p| {
                    checked.contains(*p)
                        || (now.contains(*p)
                            && rectangles[sector_of(p)].is_some_and(|rectangle| settled(p, rectangle, false, None)))
                })
                .copied()
                .collect()
        } else {
            HashSet::new()
        };
        let to_level = after.iter().filter(|p| !known.contains(*p) && !here.contains(*p)).count();
        let text = format!(
            "round {round}: {partial}{count} seeds in {grown} sectors, {equations} equations, {:.1} s; {level} -> {to_level} leaves for the level loop, {} checked by their rectangles",
            begun.elapsed().as_secs_f64(),
            here.len()
        );
        if to_level >= level {
            state.rollback(mark);
            notes.push(format!("{text}, undone"));
            break;
        }
        notes.push(text);
        taken += 1;
        added += count;
        level = to_level;
        now = after;
        checked = here;
        // The next round's rectangles: those of the leaves still going to
        // the level loop outside the box or on its face.
        let before = seeded_for.len();
        seeded_for.extend(now.iter().filter(|p| !known.contains(*p) && !checked.contains(*p) && open(p)).copied());
        if seeded_for.len() == before {
            break;
        }
    }
    if taken == 0 {
        return Ok(Err(notes.join("; ")));
    }
    let reduced: Vec<[i16; N]> = goal
        .iter()
        .filter(|g| state.ids.get(*g).is_some_and(|&id| state.table.has(id)))
        .copied()
        .collect();
    let (mut rules, mut rule_guards, mut guard_bases) = (Vec::new(), Vec::new(), Vec::new());
    let mut how = String::from("no rules");
    if !reduced.is_empty() {
        let structural = state.structural(&reduced);
        let formation = match state.formation(cx, &structural)? {
            Ok(formation) => formation,
            Err(reason) => return Ok(Err(format!("{}; its formation declined ({reason})", notes.join("; ")))),
        };
        let replayed = match reconstruct::exact_or_reconstructed(cx, state, &formation, &structural, &reduced, memory_budget)? {
            Ok(replayed) => replayed,
            Err(reason) => return Ok(Err(format!("{}; {reason}", notes.join("; ")))),
        };
        let Replayed {
            pivots,
            guard_bases: bases,
            rows,
            depths,
            reconstructed,
            ..
        } = replayed;
        guard_bases = bases;
        for (lead, (row, guards)) in pivots {
            rules.push(RawRule {
                target: state.keys[lead as usize],
                rhs: row.into_iter().skip(1).map(|(id, c)| (state.keys[id as usize], -c)).collect(),
            });
            rule_guards.push(guards);
        }
        how = format!(
            "{} rules {} ({rows} rows, {depths} depths)",
            rules.len(),
            match &reconstructed {
                Some(how) => format!("by F_p reconstruction ({how})"),
                None => "from exact rows".to_string(),
            }
        );
    }
    // Read before the caller undoes the rectangles.
    let pivoted: HashSet<[i16; N]> = known
        .iter()
        .filter(|p| state.ids.get(*p).is_some_and(|&id| state.table.has(id)))
        .copied()
        .collect();
    let note = format!(
        "the outliers' {} leaves outside the box or on its face settled inside it by leaf rectangles at their own rank ({}; {taken} rounds, {added} seeds, {} rows): {} of them reduced, {how}; {} leaves not the box's checked by their rectangles, {level} go to the level loop; {:.1} s in all",
        goal.len(),
        notes.join("; "),
        state.rows,
        reduced.len(),
        checked.len(),
        started.elapsed().as_secs_f64()
    );
    Ok(Ok(Settled {
        rules,
        guard_bases,
        rule_guards,
        leaves: now.into_iter().collect(),
        checked,
        pivoted,
        note,
    }))
}

/// Reduce `targets` (concrete, in nonzero sectors) over the seed envelope of
/// `options`. `orders` holds the order of every sector in `sectors`. With
/// `routes` (a symmetry-routed box), `sectors` holds the routed sectors'
/// representatives and their subsectors too ([`routed_sectors`]), and the
/// routed sectors seed no rows of their own. With `per_sector`, each sector
/// is bounded by the targets above it ([`tight_budgets`]), and a few
/// targets of a rank above the others may be left to the level loop
/// ([`rank_outliers`]): they stay unreduced, with no rule.
#[allow(clippy::too_many_arguments)]
pub(super) fn reduce<const N: usize>(
    sources: &SourceSystem<N>,
    targets: &[[i16; N]],
    sectors: &[[bool; N]],
    orders: &HashMap<[bool; N], IntegralOrder<N>>,
    zero: &[[bool; N]],
    options: &EnvelopeOptions,
    routes: Option<&Routes<'_, N>>,
    runtime: &Runtime<'_>,
    emit: &(dyn Fn(String) -> Result<()> + Sync),
) -> Result<Outcome<N>> {
    reconstruct::check_switch()?;
    if targets.is_empty() {
        return Ok(Outcome::Declined("no targets in nonzero sectors".into()));
    }
    let parameters = point(sources);
    let cx = Context {
        sources,
        rows: Rows {
            templates: templates(sources),
            indices: *sources.index_variables(),
            sectors: sectors.iter().copied().collect(),
            zero: zero.iter().copied().collect(),
        },
        orders,
        check: runtime.check,
        parallel: runtime.parallel,
        workers: runtime.workers,
        govern: runtime.govern,
        routes,
        max_routes: options.max_equations,
        cutoff: None,
        parallel_rows: PARALLEL_ROWS,
        stage: emit,
    };
    let templates = cx.rows.templates.len() as u128;
    // Sectors with rows of their own: all but the routed ones.
    let seeded: Vec<bool> = sectors
        .iter()
        .map(|s| routes.is_none_or(|r| !r.representative.contains_key(s)))
        .collect();
    let routed_count = seeded.iter().filter(|s| !**s).count();
    let per_sector = options.per_sector;
    let margins = (usize::from(options.dots), usize::from(options.rank));
    let outliers = if per_sector {
        let equations =
            |targets: &[[i16; N]]| seed_count(sectors, &tight_budgets(sectors, targets, margins, routes), &seeded) * templates;
        rank_outliers(targets, &equations, options)
    } else {
        None
    };
    if let Some(outliers) = &outliers {
        emit(format!(
            "envelope: {} of {} targets, of rank {} and more, e.g. {:?}, are left out of the box, for an extension of it by their rectangles once its rules are made: the box of the others has {} equations, of all {}, of these alone {}",
            outliers.left.len(),
            targets.len(),
            outliers.left.iter().map(|t| weight(t).2).min().unwrap_or(0),
            outliers.left[0],
            outliers.equations,
            outliers.full,
            outliers.alone,
        ))?;
    }
    let targets: &[[i16; N]] = outliers.as_ref().map_or(targets, |o| &o.kept);
    // Targets of routed sectors enter the box as routed columns.
    let wanted: Vec<[i16; N]> = targets
        .iter()
        .filter(|t| routes.is_some_and(|r| r.representative.contains_key(&t.map(|n| n > 0))))
        .copied()
        .collect();
    let tops: HashSet<[bool; N]> = targets.iter().map(|t| t.map(|n| n > 0)).collect();
    let (max_dots, max_rank) = targets.iter().fold((0, 0), |(d, r), t| {
        let (_, dots, rank) = weight(t);
        (d.max(dots), r.max(rank))
    });
    let index_of: HashMap<[bool; N], usize> = sectors.iter().enumerate().map(|(i, s)| (*s, i)).collect();
    // Propagated already, so that a kept box is taken against the bounds the
    // box will have.
    let mut budgets: Budgets = if per_sector {
        tight_budgets(sectors, targets, margins, routes)
    } else {
        vec![(max_dots + margins.0, max_rank + margins.1); sectors.len()]
    };
    let family = match routes {
        // A symmetry-routed box never meets an unrouted one, nor one routed
        // by another bank.
        Some(routes) => {
            let mut hasher = blake3::Hasher::new();
            hasher.update(b"envelope-box-routed-v1:");
            hasher.update(&fingerprint(sources, zero));
            hasher.update(&routes.identity);
            *hasher.finalize().as_bytes()
        }
        None => fingerprint(sources, zero),
    };
    // The bounds the incremental state holds by sector (`per_sector`).
    let mut solved: Option<Vec<Option<(usize, usize)>>> = None;
    // `per_sector`: the bounds of the last box this call eliminated, which
    // stands when a widening or check of it declines (Review E2a L1).
    let mut box_budgets: Option<Budgets> = None;
    // `per_sector`: the extensions of the state this call made.
    let mut extensions = 0usize;
    // `per_sector`: the state every box extends, perhaps one kept from an
    // earlier call over a subset of the sectors. Otherwise each box's own.
    let mut owned: Option<IncrementalEnvelope<N>> = None;
    let mut shared: Option<Arc<IncrementalEnvelope<N>>> = None;
    // `per_sector`: the rank-first state kept beside a taken box.
    let mut kept_rank_first: Option<kept::RankFirst<N>> = None;
    // The bounds of this call with those of a kept box over `old_sectors`.
    let raise = |budgets: &Budgets, old_sectors: &[[bool; N]], old_budgets: &Budgets| -> Budgets {
        let mut raised = budgets.clone();
        for (sector, budget) in old_sectors.iter().zip(old_budgets) {
            let index = index_of[sector];
            raised[index] = (raised[index].0.max(budget.0), raised[index].1.max(budget.1));
        }
        if let Some(routes) = routes {
            propagate(sectors, &mut raised, &routes.representative);
        }
        raised
    };
    // A kept box is taken only if this call's box with its bounds stays
    // within `max_equations`, and only if it raises no rank bound of the
    // call (along the routes too): [`kept::takes`] admits no higher rank
    // bound, and this checks it in release builds as well (Review E3 L3),
    // leaving such a box kept rather than building rank boxes from it.
    // Nor is one [`kept::oversized`] for this call's own box (E10, D0434): at
    // least twice its equations, of a size the F_p reconstruction may take,
    // whose passes would form the targets over the larger box's rows to save
    // the elimination of this call's own; it stays kept, and the call says
    // so (the first such box, the largest).
    let own_equations = seed_count(sectors, &budgets, &seeded) * templates;
    let priced_pivots = reconstruct::kept_box_pivots();
    let declined_kept: std::cell::Cell<Option<(usize, usize)>> = std::cell::Cell::new(None);
    let fits = |old_sectors: &[[bool; N]], old_budgets: &Budgets, rows: usize, pivots: usize| {
        let raised = raise(&budgets, old_sectors, old_budgets);
        let admitted = raised.iter().zip(&budgets).all(|(raised, own)| raised.1 == own.1)
            && seed_count(sectors, &raised, &seeded) * templates <= options.max_equations as u128;
        if admitted && kept::oversized(rows, pivots, own_equations, priced_pivots) {
            if declined_kept.get().is_none() {
                declined_kept.set(Some((rows, pivots)));
            }
            return false;
        }
        admitted
    };
    let taken = if per_sector { kept::take::<N>(&family, sectors, &budgets, orders, fits) } else { None };
    if let Some((rows, pivots)) = declined_kept.get() {
        emit(format!(
            "envelope: declined a box kept from an earlier call ({rows} rows, {pivots} pivots): at least {}x this call's own box of {own_equations} equations, whose formation the F_p reconstruction would pass over instead",
            kept::OVERSIZED
        ))?;
    }
    if let Some((state, old_sectors, old_budgets, rank_first)) = taken {
        let mut held = vec![None; sectors.len()];
        let raised = raise(&budgets, &old_sectors, &old_budgets);
        let (mut more, mut most) = (0usize, 0usize);
        for (raised, own) in raised.iter().zip(&budgets) {
            if raised.0 > own.0 {
                more += 1;
                most = most.max(raised.0 - own.0);
            }
            debug_assert_eq!(raised.1, own.1, "a kept box is admitted only if it raises no rank bound (`fits`)");
        }
        for (sector, budget) in old_sectors.iter().zip(&old_budgets) {
            held[index_of[sector]] = Some(*budget);
        }
        budgets = raised;
        let raised = if more > 0 {
            format!("; up to {most} more dots than this call's bounds in {more} sectors")
        } else {
            String::new()
        };
        emit(format!(
            "envelope: extending a box kept from an earlier call ({} of {} sectors, {} rows, {} pivots{raised})",
            old_sectors.len(),
            sectors.len(),
            state.rows,
            state.table.count
        ))?;
        solved = Some(held);
        owned = Some(state);
        kept_rank_first = rank_first;
    }
    // Default mode: the boxes this call eliminated, kept after its replay.
    let mut unkept: Vec<(Budgets, Arc<IncrementalEnvelope<N>>)> = Vec::new();
    let mut widenings = 0u8;
    // With `masters`: the leaves of the last box before its one-dot check.
    let mut checked: Option<HashSet<[i16; N]>> = None;
    // `per_sector` with `masters`: explicit new check seeds (one dot above each
    // dots-face leaf), while `budgets` holds the bounds the leaves are
    // classified by.
    let mut check_seeds: Option<Vec<[i16; N]>> = None;
    // The check's `(dots, rank = 1)` seeds for scalar leaves whose sectors
    // have never had numerator seeds (D4b), eliminated on a copy of the
    // state (D5b): see `rank1` below.
    let mut rank1_seeds: Vec<[i16; N]> = Vec::new();
    // `per_sector` with `masters`: the box before its check, whose leaves
    // stand if the check's leave more of them outside the box.
    let mut pre_check: Option<PreCheck<N>> = None;
    let bounds = |budgets: &Budgets| {
        let dots = budgets.iter().map(|b| b.0).max().unwrap_or(0);
        let rank = budgets.iter().map(|b| b.1).max().unwrap_or(0);
        (dots, rank)
    };
    let mut started_all = None;
    // `per_sector`: the leaf rectangles taken ([`leaf_rectangles`]): their
    // seeds, and the leaves outside the box (or on its face) before and
    // after each.
    let mut leaf_widened: Vec<(usize, usize, usize, usize)> = Vec::new();
    // With `masters`: the leaves outside the box or on its face that taken
    // leaf rectangles checked ([`leaf_rectangles`]): kept as masters if they
    // are leaves at the end, as the `masters` check's leaves inside the box.
    let mut rect_masters: HashSet<[i16; N]> = HashSet::new();
    'boxes: loop {
        let started = Instant::now();
        let started_all = *started_all.get_or_insert(started);
        if let Some(routes) = routes {
            propagate(sectors, &mut budgets, &routes.representative);
        }
        let (seed_dots, seed_rank) = bounds(&budgets);
        let equations = seed_count(sectors, &budgets, &seeded) * templates;
        let is_check = check_seeds.is_some();
        // Only the first box can exceed `max_equations`: a widened box or a
        // check box is counted with its routes before it is taken, and one
        // that would exceed it is not taken (the box before it stands).
        let first = widenings == 0 && checked.is_none();
        debug_assert!(first || is_check || equations <= options.max_equations as u128);
        if first && equations > options.max_equations as u128 {
            return Ok(Outcome::Declined(format!(
                "the seed box with dots <= {seed_dots} and rank <= {seed_rank} over {} sectors has {equations} equations, above max_equations = {}",
                sectors.len(),
                options.max_equations
            )));
        }
        let previous = if per_sector { solved.as_deref() } else { None };
        let reuse = if per_sector { None } else { kept::find::<N>(&family, sectors, &budgets, orders) };
        let mut seeds = if reuse.is_some() {
            check_seeds = None;
            Vec::new()
        } else if let Some(extra) = check_seeds.take() {
            extra
        } else {
            seeds(sectors, &budgets, previous, &seeded)
        };
        // None the state has eliminated already: `previous` leaves out only
        // the bounds it holds whole, not the seeds beside them (a `masters`
        // check's or leaf rectangles' of this call, or of the call that kept
        // the box), whose rows a second time would only reduce to zero (E5b).
        if per_sector
            && let Some(state) = owned.as_ref()
            && !state.seeds.is_empty()
            && !seeds.is_empty()
        {
            let have: HashSet<&[i16; N]> = state.seeds.iter().collect();
            #[cfg(test)]
            let offered = seeds.len();
            seeds.retain(|s| !have.contains(s));
            #[cfg(test)]
            HELD_SEEDS_SKIPPED.set(HELD_SEEDS_SKIPPED.get() + offered - seeds.len());
        }
        let new_equations = seeds.len() as u128 * templates;
        if reuse.is_some() {
            emit(format!(
                "envelope: reusing the box with dots <= {seed_dots}, rank <= {seed_rank} over {} sectors ({equations} equations) eliminated by an earlier call",
                sectors.len()
            ))?;
        }
        // A large box can take minutes; say what is being solved.
        if new_equations >= 100_000 {
            if previous.is_some() {
                emit(format!(
                    "envelope: eliminating {} targets over dots <= {seed_dots}, rank <= {seed_rank} per sector: {} new seeds over {} sectors, {new_equations} new equations of {equations}",
                    targets.len(),
                    seeds.len(),
                    sectors.len()
                ))?;
            } else {
                emit(format!(
                    "envelope: eliminating {} targets over dots <= {seed_dots}, rank <= {seed_rank}: {} seeds over {} sectors, {equations} equations",
                    targets.len(),
                    seeds.len(),
                    sectors.len()
                ))?;
            }
        }
        // The `masters` check's rank-1 seeds (D4b) are eliminated on a copy of
        // the state (D5b), never on the state itself, which is kept for later
        // calls: there the check's rank-1 rows would let new targets reduce
        // onto rank-1 integrals the order puts below dotted scalars, which lie
        // outside every rank-0 box and widen it rank by rank (`D0247`,
        // `D1631`, `D2302`: rank-2 and rank-3 boxes of 0.36-1.95 M
        // equations). The copy's reduction is taken only if it reaches no
        // leaf outside the box that the dot check alone does not reach (see
        // `rank1_escapes`). A state larger than a box the fit may keep is
        // not copied, and its check is the dot check alone.
        let mut rank1: Option<Rank1Check<N>> = None;
        let mut rank1_note: Option<String> = None;
        // The rank-1 seeds for the rank-first elimination (E1), the bytes its
        // state is estimated at, and where the check's dot seeds start among
        // the state's seeds.
        let mut rank_first_seeds: Option<Vec<[i16; N]>> = None;
        let mut rank_first_estimate = 0usize;
        let mut check_from = 0usize;
        // Time spent copying and eliminating the D5b copy, and on the
        // rank-first elimination (E1): reported apart from the box's own
        // elimination, formation and exact rows (Review E1 M1).
        let mut copy_time = Duration::ZERO;
        let mut rank_first_time = Duration::ZERO;
        // `fallback`: the copy is judged by [`settled`] (Review E1 L1).
        let mut copy_settled = false;
        // The state before a `per_sector` check, to undo the check if its
        // leaves are not taken (see `pre_check`).
        let mut check_mark: Option<Mark> = None;
        if per_sector {
            let state = owned.get_or_insert_with(|| IncrementalEnvelope::new(parameters.clone()));
            check_from = state.seeds.len();
            // A widening or a check extends a box eliminated in full: if its
            // extension declines (its rows leave the targets' subsectors or
            // its routes outgrow `max_routes`), it is undone and the box
            // before it stands, as when it would exceed `max_equations`
            // (Review E2a L1). Only the first box declines the envelope.
            let mark = (!first).then(|| state.mark());
            if is_check {
                check_mark = mark;
            }
            let mut extended = state.extend(&cx, seeds, &wanted)?;
            if extended.is_ok() && extend_fault(extensions) {
                extended = Err("a test fault".into());
            }
            extensions += 1;
            if let Err(reason) = extended {
                let (Some(mark), Some(before)) = (mark, box_budgets.clone()) else {
                    return Ok(Outcome::Declined(reason));
                };
                state.rollback(mark);
                let (dots, rank) = bounds(&before);
                emit(format!(
                    "envelope: {} not taken: {reason}; the box with dots <= {dots}, rank <= {rank} stands",
                    if is_check { "masters check" } else { "widening" }
                ))?;
                budgets = before;
                widenings = options.widenings;
                if is_check {
                    // Nothing is verified: no leaf is kept as a master.
                    checked = Some(HashSet::new());
                    pre_check = None;
                    rank1_seeds.clear();
                }
                // The next round extends the box by nothing and reduces
                // over it.
                continue;
            }
            // The check's seeds fill no rectangle of `budgets`: the state
            // keeps holding the bounds before it (and more).
            if !is_check {
                solved = Some(budgets.iter().map(|b| Some(*b)).collect());
                box_budgets = Some(budgets.clone());
            }
            if is_check && !rank1_seeds.is_empty() {
                let extra = std::mem::take(&mut rank1_seeds);
                let count = extra.len();
                let bytes = state.bytes();
                // The rank-first state holds the box's rows and the rank-1
                // rows: the box's bytes per row over both (Review E1 L2). It
                // is bounded like a box the fit may keep, as the copy is. A
                // kept rank-first state it extends holds bytes of its own:
                // it is counted at those, with the box's bytes per row for
                // the rows it lacks (Review E3 M2).
                let templates = cx.rows.templates.len();
                let rows = state.rows + count * templates;
                rank_first_estimate = bytes.saturating_mul(rows) / state.rows.max(1);
                if let Some(kept) = &kept_rank_first {
                    let have: HashSet<&[i16; N]> = kept.state.seeds.iter().collect();
                    let lacked = state.seeds.iter().chain(&extra).filter(|s| !have.contains(s)).count() * templates;
                    let per_row = bytes / state.rows.max(1);
                    rank_first_estimate = rank_first_estimate.max(kept.state.bytes().saturating_add(lacked.saturating_mul(per_row)));
                }
                let order = rank1_order()?;
                copy_settled = order == Rank1Order::Fallback;
                if order != Rank1Order::Standard && rank_first_estimate <= runtime.kept_bytes {
                    rank_first_seeds = Some(extra.clone());
                }
                if order == Rank1Order::RankFirst {
                    rank1_note = Some(if rank_first_seeds.is_some() {
                        format!("rank-1 check: {count} seeds")
                    } else {
                        format!(
                            "rank-1 check skipped: its rank-first state would hold about {rank_first_estimate} bytes, above the kept-box bound {}; the dot check stands",
                            runtime.kept_bytes
                        )
                    });
                } else if bytes <= runtime.kept_bytes {
                    // The copy is admitted for as long as it lives: its
                    // elimination, formation and exact replay admit their own
                    // working sets on top (nested, at once).
                    let reservation = (cx.govern)(bytes)?;
                    let copying = Instant::now();
                    let mut copy = state.clone();
                    let copied = copying.elapsed();
                    let mut extended = copy.extend(&cx, extra, &wanted)?;
                    copy_time = copying.elapsed();
                    if extended.is_ok() && rank1_fault(Rank1Fault::Extend) {
                        extended = Err("a test fault".into());
                    }
                    match extended {
                        Ok(()) => {
                            rank1_note = Some(format!(
                                "rank-1 check: {count} seeds on a copy of the box ({:.1} MB copied in {:.3} s, {} rows over {} unknowns in {:.1} s)",
                                bytes as f64 / 1e6,
                                copied.as_secs_f64(),
                                copy.rows,
                                copy.unknowns(),
                                copy_time.as_secs_f64(),
                            ));
                            let reservation = govern_measured(cx.govern, reservation, copy.bytes())?;
                            rank1 = Some(Rank1Check {
                                state: copy,
                                marks: None,
                                _reservation: reservation,
                            });
                        }
                        Err(reason) => {
                            rank1_note = Some(format!("rank-1 check declined ({reason}); the dot check stands"));
                            rank_first_seeds = None;
                        }
                    }
                } else {
                    rank_first_seeds = None;
                    rank1_note = Some(format!(
                        "rank-1 check skipped: the box holds {bytes} bytes, above the kept-box bound {}; the dot check stands",
                        runtime.kept_bytes
                    ));
                }
            }
        } else if let Some(reuse) = reuse {
            shared = Some(reuse);
        } else {
            let mut state = IncrementalEnvelope::new(parameters.clone());
            if let Err(reason) = state.extend(&cx, seeds, &wanted)? {
                return Ok(Outcome::Declined(reason));
            }
            let state = Arc::new(state);
            // Kept only once a replay succeeded (below): a box whose exact
            // replay declines would decline again for every later call.
            unkept.push((budgets.clone(), Arc::clone(&state)));
            shared = Some(state);
        }
        let base: &IncrementalEnvelope<N> = match (&owned, &shared) {
            (Some(state), _) if per_sector => state,
            (_, Some(state)) => state,
            _ => unreachable!("a box was eliminated"),
        };
        let eliminated = started.elapsed();
        // The targets' leaves (expansions at the modular point) in a state.
        let leaves_of = |state: &IncrementalEnvelope<N>| -> Vec<[i16; N]> {
            let mut leaves: BTreeSet<u32> = BTreeSet::new();
            let mut acc = Accumulator::new(state.unknowns());
            for target in targets {
                // A target in no row is its own leaf.
                if let Some(&first) = state.ids.get(target) {
                    leaves.extend(state.expand(&mut acc, first).into_iter().map(|e| e.0));
                }
            }
            let mut powers: Vec<[i16; N]> = leaves.iter().map(|&l| state.keys[l as usize]).collect();
            for target in targets {
                if !state.ids.contains_key(target) {
                    powers.push(*target);
                }
            }
            powers
        };
        let mut leaf_powers = leaves_of(base);
        // A leaf's bounds in a box (`budgets`, or the box before its check).
        let budget_in = |budgets: &Budgets, p: &[i16; N]| budgets[index_of[&p.map(|n| n > 0)]];
        let budget_of = |p: &[i16; N]| budget_in(&budgets, p);
        // A leaf of a routed sector has no route (it is no box bound's
        // fault): the level loop searches it, and it is never kept.
        let routed_leaf = |p: &[i16; N]| !seeded[index_of[&p.map(|n| n > 0)]];
        let beyond_in = |budgets: &Budgets, p: &[i16; N]| {
            let (_, dots, rank) = weight(p);
            let (d, r) = budget_in(budgets, p);
            dots > d || rank > r
        };
        let beyond = |p: &[i16; N]| beyond_in(&budgets, p);
        // A leaf kept as a master without a sector search ([`interior`]
        // below): inside the box, off its faces, in a seeded sector, and a
        // leaf before the check (`checked`, when the call is a check) too
        // ([`settled`]).
        let is_settled =
            |p: &[i16; N], checked: Option<&HashSet<[i16; N]>>| settled(p, budget_of(p), routed_leaf(p), checked);
        // The rank-1 check's reduction is taken only if every leaf it reaches
        // outside the box (in a routed sector too) is one the dot check
        // reaches as well. A dotted scalar it reduces onto an unreduced
        // rank-1 integral (which the order puts below it) would bring that
        // integral to the level loop, and its derivatives to every later box
        // (the five-loop banana's `[2, 2, 1, 1, 1, 1]` reaches
        // `[1, 1, 1, 1, 1, 1, -1, ...]`: a change of basis, not a reduction).
        // `fallback` judges its copy as the rank-first state is judged
        // ([`settled`], Review E1 L1): a new leaf on the box's face or not
        // checked before the check would go to a sector search too. The dot
        // check's leaves stand if the copy is not taken, or if its formation
        // or exact replay declines below.
        let mut dot_leaves: Option<Vec<[i16; N]>> = None;
        if let Some(copy) = &rank1 {
            let checked_leaves = leaves_of(&copy.state);
            let known: HashSet<[i16; N]> = leaf_powers.iter().copied().collect();
            let escaped = if copy_settled {
                rank_first_escapes(&checked_leaves, &known, |p| is_settled(p, checked.as_ref()))
            } else {
                rank1_escapes(&checked_leaves, &known, &beyond, &routed_leaf, max_rank)
            };
            let note = rank1_note.as_mut().expect("a rank-1 copy has its note");
            if let Some(example) = escaped.first() {
                if copy_settled {
                    let _ = write!(
                        note,
                        ", not taken: {} leaves the dot check does not reach would go to a sector search, e.g. {example:?}",
                        escaped.len()
                    );
                } else {
                    let _ = write!(
                        note,
                        ", not taken: it reaches {} leaves outside the box the dot check does not, e.g. {example:?}",
                        escaped.len()
                    );
                }
                if rank_first_seeds.is_none() {
                    note.push_str("; the dot check stands");
                }
                emit(format!("envelope: {note}"))?;
                rank1 = None;
            } else {
                note.push_str(", taken");
                rank_first_seeds = None;
                dot_leaves = Some(std::mem::replace(&mut leaf_powers, checked_leaves));
            }
        }
        // The rank-first elimination of the check (E1): the box before its
        // check with the rank-1 seeds, then the check's dot seeds, in the
        // rank-first order, where every integral with a numerator is harder
        // than every scalar one. The scalar pivots then span every scalar
        // relation the rows hold, and the scalar targets reduce onto scalar
        // leaves only: a dotted scalar the rank-1 rows reduce is reduced, and
        // one they only trade for a rank-1 integral (which the solvers' order
        // puts below it) stays a leaf. It is taken only if every leaf it
        // reaches that the dot check does not is kept as a master without a
        // sector search ([`rank_first_escapes`]), so that it sends no new
        // integral to a sector search; a leaf is checked if it was a leaf
        // before the check's dot seeds in either order. The state it extends
        // is never touched. A taken rank-first state is kept beside the box
        // (E3), rolled back to before the check's dot seeds, so that it
        // holds the rows of one call's box and rank-1 seeds, and no more
        // (Review E3 M2, L2); a later call extends it whole only if every
        // seed it holds is one that call eliminates before its dot seeds too
        // (its box's or its rank-1 seeds), else it rolls it back to its box.
        // The state before the dot seeds then holds exactly the call's box
        // and rank-1 rows, as a new one would: which leaves are leaves
        // before the check (`before`) does not depend on earlier calls.
        let mut rank1_checked: Option<HashSet<[i16; N]>> = None;
        if let Some(extra) = rank_first_seeds.take() {
            let known: HashSet<[i16; N]> = leaf_powers.iter().copied().collect();
            // Admitted at the estimate made when the check was planned (the
            // box's bytes per row over its rows and the rank-1 rows), then
            // re-estimated at its measured bytes once taken. While it is
            // eliminated, its own admission counts its pivots again: nested
            // and conservative.
            let reservation = (cx.govern)(rank_first_estimate)?;
            let building = Instant::now();
            // The rank-first state kept beside the box this call took
            // (`per_sector`), extended by the seeds it lacks; else a new one.
            // `boxed`: the state up to the end of the box's seeds, if known
            // (a whole kept state keeps its own mark).
            let box_seeds = &base.seeds[..check_from];
            let mut reused = None;
            let (mut state, boxed) = match kept_rank_first.take() {
                Some(kept::RankFirst { mut state, boxed }) => {
                    let (rows, pivots) = (state.rows, state.table.count);
                    let first: HashSet<&[i16; N]> = box_seeds.iter().chain(&extra).collect();
                    if state.seeds.iter().all(|s| first.contains(s)) {
                        reused = Some(format!("{rows} rows, {pivots} pivots"));
                        (state, Some(boxed))
                    } else if state.seeds[..boxed.seeds].iter().all(|s| first.contains(s)) {
                        state.rollback(boxed);
                        reused = Some(format!(
                            "{rows} rows, {pivots} pivots, rolled back to its box's {} rows: it held rank-1 seeds this call does not",
                            state.rows
                        ));
                        (state, None)
                    } else {
                        (IncrementalEnvelope::new_rank_first(parameters.clone()), None)
                    }
                }
                None => (IncrementalEnvelope::new_rank_first(parameters.clone()), None),
            };
            let have: HashSet<[i16; N]> = state.seeds.iter().copied().collect();
            let lacks = |seeds: &[[i16; N]]| -> Vec<[i16; N]> { seeds.iter().filter(|s| !have.contains(*s)).copied().collect() };
            let mut extended = state.extend(&cx, lacks(box_seeds), &wanted)?;
            let boxed = boxed.unwrap_or_else(|| state.mark());
            if extended.is_ok() {
                extended = state.extend(&cx, lacks(&extra), &wanted)?;
            }
            let mut before = HashSet::new();
            let mut checked_mark = None;
            if extended.is_ok() {
                checked_mark = Some(state.mark());
                before = leaves_of(&state).into_iter().collect();
                extended = state.extend(&cx, lacks(&base.seeds[check_from..]), &wanted)?;
            }
            if extended.is_ok() && rank1_fault(Rank1Fault::Extend) {
                extended = Err("a test fault".into());
            }
            let note = rank1_note.as_mut().expect("a rank-1 check has its note");
            if let Some(reused) = reused {
                let _ = write!(note, "; extending a rank-first state kept from an earlier call ({reused})");
            }
            match extended {
                Err(reason) => {
                    rank_first_time = building.elapsed();
                    let _ = write!(note, "; rank-first elimination declined ({reason}); the dot check stands");
                }
                Ok(()) => {
                    let mut checked_leaves = leaves_of(&state);
                    rank_first_time = building.elapsed();
                    // Test faults (Review E1 M2): a leaf the dot check does
                    // not reach that a sector search would take.
                    if rank1_fault(Rank1Fault::Escape)
                        && let Some(&leaf) = checked_leaves.first()
                        && let Some(axis) = (0..N).find(|&a| leaf[a] > 0)
                    {
                        let mut escape = leaf;
                        escape[axis] += 64;
                        checked_leaves.push(escape);
                    }
                    let made_up = |face: bool| -> Option<[i16; N]> {
                        checked_leaves.iter().filter(|p| !routed_leaf(p)).find_map(|p| {
                            let (d, r) = budget_of(p);
                            if r > 0 && weight(p).2 == r {
                                return None;
                            }
                            let layers = if face { d..d + usize::from(d > 0) } else { 0..d.max(1) };
                            layers.flat_map(|dots| dot_layer(p, dots)).find(|q| {
                                !known.contains(q) && !before.contains(q) && !checked.as_ref().is_some_and(|c| c.contains(q))
                            })
                        })
                    };
                    let face_leaf = rank1_fault(Rank1Fault::EscapeFace).then(|| made_up(true)).flatten();
                    let unchecked_leaf = rank1_fault(Rank1Fault::EscapeUnchecked).then(|| made_up(false)).flatten();
                    checked_leaves.extend(face_leaf.into_iter().chain(unchecked_leaf));
                    if rank1_fault(Rank1Fault::EscapeRouted)
                        && let Some(corner) = sectors
                            .iter()
                            .zip(&seeded)
                            .filter(|(_, seeded)| !**seeded)
                            .map(|(sector, _)| sector.map(i16::from))
                            .find(|corner| !known.contains(corner))
                    {
                        checked_leaves.push(corner);
                    }
                    if rank1_fault(Rank1Fault::Checked)
                        && let Some(dot_checked) = checked.as_mut()
                        && let Some(&leaf) = checked_leaves
                            .iter()
                            .find(|p| before.contains(*p) && dot_checked.contains(*p) && is_settled(p, None))
                    {
                        dot_checked.remove(&leaf);
                        let _ = write!(note, "; the dot check's record forgets {leaf:?} (a test fault)");
                    }
                    let mut before = before;
                    before.extend(checked.iter().flatten().copied());
                    let escaped = rank_first_escapes(&checked_leaves, &known, |p| is_settled(p, Some(&before)));
                    let _ = write!(
                        note,
                        "; rank-first: {} rows over {} unknowns, {} pivots in {:.1} s (route rows {:.1} s, row setup {:.1} s, pivots {:.1} s), {} leaves (the dot check's {})",
                        state.rows,
                        state.unknowns(),
                        state.table.count,
                        rank_first_time.as_secs_f64(),
                        state.routing.as_secs_f64(),
                        state.setup.as_secs_f64(),
                        state.pivoting.as_secs_f64(),
                        checked_leaves.len(),
                        leaf_powers.len(),
                    );
                    if let Some(example) = escaped.first() {
                        let _ = write!(
                            note,
                            ", not taken: {} leaves the dot check does not reach would go to a sector search, e.g. {example:?}; the dot check stands",
                            escaped.len()
                        );
                    } else {
                        note.push_str(", taken");
                        let reservation = govern_measured(cx.govern, reservation, state.bytes())?;
                        rank1_checked = Some(before);
                        dot_leaves = Some(std::mem::replace(&mut leaf_powers, checked_leaves));
                        rank1 = Some(Rank1Check {
                            state,
                            marks: checked_mark.map(|checked| (boxed, checked)),
                            _reservation: reservation,
                        });
                    }
                }
            }
        }
        // Leaves that are no seed (a row reached them from inside the box),
        // in any sector, and leaves of a target's own sector (of any sector
        // with `per_sector`) on a nonzero face of the box, whose own rows
        // reach outside it.
        let outside_in = |budgets: &Budgets, leaves: &[[i16; N]]| -> Vec<[i16; N]> {
            leaves.iter().filter(|p| !routed_leaf(p) && beyond_in(budgets, p)).copied().collect()
        };
        let outside_of = |leaves: &[[i16; N]]| outside_in(&budgets, leaves);
        let on_face = |budgets: &Budgets, p: &[i16; N]| {
            let (_, dots, rank) = weight(p);
            let (d, r) = budget_in(budgets, p);
            (d > 0 && dots == d) || (r > 0 && rank == r)
        };
        let boundary_in = |budgets: &Budgets, leaves: &[[i16; N]]| -> Vec<[i16; N]> {
            leaves
                .iter()
                .filter(|p| !routed_leaf(p))
                .filter(|p| per_sector || tops.contains(&p.map(|n| n > 0)))
                .filter(|p| on_face(budgets, p))
                .copied()
                .collect()
        };
        let boundary_of = |leaves: &[[i16; N]]| boundary_in(&budgets, leaves);
        let mut outside = outside_of(&leaf_powers);
        let mut boundary = boundary_of(&leaf_powers);
        // The `per_sector` masters check is taken only if it leaves no more
        // leaves outside its box than the box before it left outside its own
        // (E2a), the discipline of the rank-1 check (`rank1_escapes`): its
        // rows may trade a leaf on the dots face for integrals one dot and
        // more beyond the box (`D2603::part0`: 72 leaves outside before the
        // check and 104 after, 79 of them with two dots), which the level
        // loop then searches, with their derivatives in every later round. A
        // check not taken is undone ([`IncrementalEnvelope::rollback`]), so
        // that the box kept for later calls holds none of its rows; the
        // leaves of the box before it stand, and those of them that are
        // leaves of the check's own reduction too, inside the check's box
        // and off its faces, are its masters, as when it is taken
        // (`verified`), and so are only those a taken rank-1 check leaves
        // too. The rank-1 check refines the dot check
        // and reaches no new leaf outside the box, so it is judged with it;
        // if it declines in its formation, the dot check is judged alone
        // (below).
        let mut verified: Option<HashSet<[i16; N]>> = None;
        if let Some(pre) = &pre_check
            && is_check
            && untaken(outside.len(), pre.outside, false)
        {
            let before: HashSet<[i16; N]> = pre.leaves.iter().copied().collect();
            // Verified by the dot check (whose leaves a taken rank-1 check
            // holds aside) and by a taken rank-1 check, whose own leaves
            // `leaf_powers` then are: the rows of either are exact, so a leaf
            // either reduces is no master, though the check is undone. (When
            // the dot check adds no seed to the box, its leaves are those
            // before it, and only the rank-1 check tells them apart.)
            let rank1_leaves: Option<HashSet<[i16; N]>> = dot_leaves.is_some().then(|| leaf_powers.iter().copied().collect());
            // Leaves leaf rectangles checked (outside the box) too, if the
            // check leaves them as well.
            let masters: HashSet<[i16; N]> = dot_leaves
                .as_deref()
                .unwrap_or(&leaf_powers)
                .iter()
                .filter(|p| is_settled(p, Some(&before)) || (rect_masters.contains(*p) && before.contains(*p)))
                .filter(|p| rank1_leaves.as_ref().is_none_or(|leaves| leaves.contains(*p)))
                .copied()
                .collect();
            let example = outside
                .iter()
                .find(|p| !before.contains(*p))
                .or(outside.first())
                .map_or_else(String::new, |p| format!(", e.g. {p:?}"));
            emit(format!(
                "envelope: masters check not taken: {} leaves lie outside its box, {} lay outside the box before it{example}; the check is undone, and {} of the {} leaves before it are kept as masters",
                outside.len(),
                pre.outside,
                masters.len(),
                pre.leaves.len(),
            ))?;
            if let Some(note) = rank1_note.as_mut() {
                note.push_str("; not taken with the dot check");
            }
            rank1 = None;
            dot_leaves = None;
            rank1_checked = None;
            owned
                .as_mut()
                .expect("a per_sector check extends its state")
                .rollback(check_mark.take().expect("a per_sector check marks its state"));
            leaf_powers = pre.leaves.clone();
            outside = outside_in(&pre.budgets, &leaf_powers);
            boundary = boundary_in(&pre.budgets, &leaf_powers);
            verified = Some(masters);
        }
        while checked.is_none() && !(outside.is_empty() && boundary.is_empty()) && widenings < options.widenings {
            // Leaves leaf rectangles checked need no widening (below).
            if per_sector && outside.iter().chain(&boundary).all(|p| rect_masters.contains(p)) {
                break;
            }
            // Counted as it will be eliminated, with its routes
            // ([`widened_by_leaves`]).
            let next = if per_sector {
                widened_by_leaves(sectors, &budgets, &index_of, outside.iter().chain(&boundary), routes)
            } else {
                let dots_face = seed_dots > 0;
                let rank_face = seed_rank > 0;
                let more_dots = outside.iter().any(|p| weight(p).1 > seed_dots)
                    || (dots_face && boundary.iter().any(|p| weight(p).1 == seed_dots));
                let more_rank = outside.iter().any(|p| weight(p).2 > seed_rank)
                    || (rank_face && boundary.iter().any(|p| weight(p).2 == seed_rank));
                let mut next = budgets.clone();
                for b in &mut next {
                    *b = (b.0 + usize::from(more_dots), b.1 + usize::from(more_rank));
                }
                if let Some(routes) = routes {
                    propagate(sectors, &mut next, &routes.representative);
                }
                next
            };
            let equations = seed_count(sectors, &next, &seeded) * templates;
            // E11 (Fix 1): the rank outliers' rectangles take the bounds the
            // box holds ([`rectangle_seeds`]: the sector's held dots), so a
            // widening raises their extension of the box too, which
            // [`reduce_outliers`] declines above `max_equations`. A widening
            // is taken only if the widened box and the outliers' extension of
            // it fit together; otherwise the leaf rectangles below run, which
            // keep the box's bounds and with them the outliers' extension.
            // D2096 (Wave 8): 31 one-dot leaves outside its first box of
            // 126,450 equations widened 401 sectors from dots 0 to 2, a box
            // of 2,891,625 equations (968 s to eliminate), and its 20 rank-3
            // outliers' rectangles grew from 6,283 seeds to 157,160, an
            // extension of 6,826,775 equations that declined, so the outliers
            // went to a level loop that never converged. Refusing the
            // widening (2,891,625 + 3,929,000 > 3 M), the leaf rectangles
            // took 416,925 equations, and the envelope reduced all 20
            // outliers in 605 s at 8 workers (Diag E11).
            let outlier_equations: u128 = match &outliers {
                Some(o) if per_sector && !o.left.is_empty() && equations <= options.max_equations as u128 => {
                    let boxed: Vec<[i16; N]> = self::seeds(sectors, &next, None, &seeded);
                    let have: HashSet<&[i16; N]> = boxed.iter().collect();
                    let (extra, _) = rectangle_seeds(sectors, &seeded, &next, &o.left, routes, 0, &have);
                    extra.len() as u128 * templates
                }
                _ => 0,
            };
            let with_outliers = |what: &str| {
                if outlier_equations > 0 {
                    format!(
                        "{what}the rank outliers' rectangles at its bounds {outlier_equations} more, {} in all",
                        equations + outlier_equations
                    )
                } else {
                    String::new()
                }
            };
            let example = outside.first().or(boundary.first()).expect("a leaf");
            if equations + outlier_equations <= options.max_equations as u128 {
                let grown = next.iter().zip(&budgets).filter(|(a, b)| a != b).count();
                emit(format!(
                    "envelope widened from dots <= {seed_dots}, rank <= {seed_rank}: {} leaves lie outside the box and {} on its face in the targets' sectors, e.g. {example:?}; the next box has {equations} equations{}{}",
                    outside.len(),
                    boundary.len(),
                    if per_sector { format!(" ({grown} sectors grow)") } else { String::new() },
                    with_outliers("; "),
                ))?;
                widenings += 1;
                budgets = next;
                // The leaves are judged by the widened box again.
                rect_masters.clear();
                continue 'boxes;
            }
            emit(format!(
                "envelope not widened from dots <= {seed_dots}, rank <= {seed_rank}: the next box has {equations} equations{}, above max_equations = {}; {} leaves outside the box and {} on its face go to the level loop{}",
                with_outliers(" and "),
                options.max_equations,
                outside.len(),
                boundary.len(),
                weight_histogram(&outside),
            ))?;
            if !per_sector {
                break;
            }
            // E5b, E6.4a: the L-shaped widening ([`leaf_rectangles`]): each
            // leaf outside the box or on its face, and not checked by an
            // earlier round, gets a rectangle of its own in its sector and
            // their subsectors, one dot (rank) beyond it where it lies
            // outside or on a face, at its own rank (dots) otherwise, seeded
            // beside the box. The box's
            // bounds stay: every leaf is still judged by them. A leaf outside
            // the box or on its face that was a leaf before the rectangles,
            // still is one after them, and lies inside its sector's
            // rectangle and off its faces (`settled` by the rectangle) has
            // its check as a leaf inside the box has the `masters` check's
            // (one dot above it at its own rank, in its sector and their
            // subsectors): with `masters` it may be kept as a master; every
            // other leaf outside the box or on its face goes to the level
            // loop. (On the sunrises, the leaves outside a box below their
            // dots are the family's dotted masters, which no rectangle
            // reduces.) Taken only if fewer leaves then go to the level loop
            // than before, new ones counted too (the `masters` check's rows
            // traded 72 outside leaves of `D2603::part0` for 104); otherwise
            // its rows are undone ([`IncrementalEnvelope::rollback`]) and the
            // box stands. Seeds the state holds already are not added again.
            let state = owned.as_mut().expect("a per_sector box extends its state");
            // A leaf may lie both outside the box and on its face.
            let open: Vec<[i16; N]> = outside
                .iter()
                .chain(&boundary)
                .filter(|p| !rect_masters.contains(*p))
                .copied()
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            if open.is_empty() {
                break;
            }
            let before = open.len();
            let known: HashSet<[i16; N]> = leaf_powers.iter().copied().collect();
            let have: HashSet<[i16; N]> = state.seeds.iter().copied().collect();
            let previous: Vec<Option<(usize, usize)>> = budgets.iter().map(|b| Some(*b)).collect();
            let mut note: Option<String> = None;
            let mut taken: Option<(String, Vec<[i16; N]>, HashSet<[i16; N]>, usize)> = None;
            'rectangles: {
                let rectangles_of = |leaves: &[[i16; N]]| -> (Vec<Option<(usize, usize)>>, Vec<[i16; N]>) {
                    let rectangles = leaf_rectangles(sectors, &budgets, &index_of, leaves.iter(), routes);
                    let bounds: Budgets = rectangles.iter().zip(&budgets).map(|(r, b)| r.unwrap_or(*b)).collect();
                    let extra: Vec<[i16; N]> = self::seeds(sectors, &bounds, Some(previous.as_slice()), &seeded)
                        .into_iter()
                        .filter(|s| !have.contains(s))
                        .collect();
                    (rectangles, extra)
                };
                let fits = |count: usize| (state.seeds.len() + count) as u128 * templates <= options.max_equations as u128;
                let (mut rectangles, mut extra) = rectangles_of(&open);
                let mut partial = String::new();
                if !extra.is_empty() && !fits(extra.len()) {
                    let union = (extra.len(), (state.seeds.len() + extra.len()) as u128 * templates);
                    let selected = cheapest_first(
                        &open,
                        &|leaf| rectangles_of(&[leaf]).1.len(),
                        &|leaves| rectangles_of(leaves),
                        &|(_, extra)| fits(extra.len()),
                    );
                    let Some((leaves, (some_rectangles, some_extra))) = selected else {
                        let grown = rectangles
                            .iter()
                            .zip(&budgets)
                            .filter(|(r, b)| r.is_some_and(|r| r.0 > b.0 || r.1 > b.1))
                            .count();
                        note = Some(format!(
                            "{} seeds in {grown} sectors, {} equations, above max_equations, as is each of its {} leaves' rectangles alone",
                            union.0,
                            union.1,
                            open.len()
                        ));
                        break 'rectangles;
                    };
                    partial = format!(
                        "cheapest first, the rectangles of {} of {} leaves (all {}: {} seeds, {} equations, above max_equations), ",
                        leaves.len(),
                        open.len(),
                        open.len(),
                        union.0,
                        union.1
                    );
                    (rectangles, extra) = (some_rectangles, some_extra);
                }
                if extra.is_empty() {
                    break 'rectangles;
                }
                let count = extra.len();
                let grown = rectangles
                    .iter()
                    .zip(&budgets)
                    .filter(|(r, b)| r.is_some_and(|r| r.0 > b.0 || r.1 > b.1))
                    .count();
                let equations = (state.seeds.len() + count) as u128 * templates;
                if equations > options.max_equations as u128 {
                    note = Some(format!("{count} seeds in {grown} sectors, {equations} equations, above max_equations"));
                    break 'rectangles;
                }
                let mark = state.mark();
                let begun = Instant::now();
                let extended = state.extend(&cx, extra, &wanted)?;
                extensions += 1;
                if let Err(reason) = extended {
                    state.rollback(mark);
                    note = Some(format!("{count} seeds in {grown} sectors declined ({reason})"));
                    break 'rectangles;
                }
                let leaves = leaves_of(state);
                let (out, face) = (outside_of(&leaves), boundary_of(&leaves));
                // Checked by the rectangles: by this round's, or kept from an
                // earlier round's and still a leaf.
                let checked_here: HashSet<[i16; N]> = if options.masters {
                    out.iter()
                        .chain(&face)
                        .filter(|p| {
                            rect_masters.contains(*p)
                                || (known.contains(*p)
                                    && rectangles[index_of[&p.map(|n| n > 0)]].is_some_and(|rectangle| {
                                        settled(p, rectangle, routed_leaf(p), None)
                                    }))
                        })
                        .copied()
                        .collect()
                } else {
                    HashSet::new()
                };
                let after = out.iter().chain(&face).filter(|p| !checked_here.contains(*p)).collect::<HashSet<_>>().len();
                let text = format!(
                    "at the leaves' own rank: {partial}{count} seeds in {grown} sectors, {equations} equations; {} -> {} leaves outside the box, {} -> {} on its face, {} of them checked by their rectangles; {before} -> {after} go to the level loop ({:.1} s)",
                    outside.len(),
                    out.len(),
                    boundary.len(),
                    face.len(),
                    checked_here.len(),
                    begun.elapsed().as_secs_f64()
                );
                if after < before && !leaf_rectangles_untaken() {
                    taken = Some((text, leaves, checked_here, count));
                    break 'rectangles;
                }
                state.rollback(mark);
                note = Some(format!("{text}, undone"));
            }
            let Some((text, leaves, checked_here, count)) = taken else {
                if let Some(note) = note {
                    emit(format!(
                        "envelope: leaf rectangles not taken from dots <= {seed_dots}, rank <= {seed_rank}: {note}; the box stands"
                    ))?;
                }
                break;
            };
            leaf_powers = leaves;
            outside = outside_of(&leaf_powers);
            boundary = boundary_of(&leaf_powers);
            rect_masters = checked_here;
            let open_after = outside.iter().chain(&boundary).filter(|p| !rect_masters.contains(*p)).collect::<HashSet<_>>().len();
            leaf_widened.push((count, before, open_after, rect_masters.len()));
            emit(format!(
                "envelope widened by leaf rectangles from dots <= {seed_dots}, rank <= {seed_rank}, its bounds kept: {text}"
            ))?;
            widenings += 1;
        }
        // A leaf is kept as a master only if one more dot does not reduce it
        // either: derivatives add dots, and a leaf a larger box reduces would
        // otherwise bring its derivatives into the basis too. With
        // `per_sector` the dot is added only in the leaves' sectors and their
        // subsectors. Rows of supersectors' seeds can reach a leaf as well,
        // so this check is weaker than the global one, not equivalent to it:
        // a leaf the global check box would reduce through a supersector's
        // rows may pass it. That is sound, as a kept master that a larger
        // search would reduce only enlarges the basis; and the leaves it keeps
        // are still leaves of a box that holds every row of their own
        // sectors one dot higher.
        if options.masters && checked.is_none() && per_sector {
            // `per_sector`: each leaf in the box is checked one dot higher at
            // its own rank only, in its sector and their subsectors: a
            // derivative adds a dot and keeps the rank. A leaf with fewer
            // dots than its sector's bound already has its check rectangle
            // in the box; one on the dots face (which is kept only if this
            // check passes) adds the seeds of its sector one dot up, at no
            // more than its own rank. Leaves outside the box are kept only if
            // leaf rectangles checked them (above).
            let mut next = budgets.clone();
            let mut rectangles = budgets.clone();
            let mut grown = HashSet::new();
            for p in &leaf_powers {
                let (_, dots, rank) = weight(p);
                let (d, r) = budget_of(p);
                if routed_leaf(p) || dots != d || rank > r || (r > 0 && rank == r) {
                    continue;
                }
                let leaf = p.map(|n| n > 0);
                for (index, sector) in sectors.iter().enumerate() {
                    if (0..N).all(|a| !sector[a] || leaf[a]) && budgets[index].0 < dots + 1 {
                        next[index].0 = next[index].0.max(dots + 1);
                        rectangles[index].0 = rectangles[index].0.max(dots + 1);
                        rectangles[index].1 = if grown.insert(index) { rank } else { rectangles[index].1.max(rank) };
                    }
                }
            }
            // A routed sector seeds no rows: its check rectangle goes to its
            // representative and the representative's subsectors, as its
            // bounds do (`propagate`).
            if let Some(routes) = routes {
                loop {
                    let mut changed = false;
                    for index in 0..sectors.len() {
                        let Some(rep) = routes.representative.get(&sectors[index]) else { continue };
                        if !grown.contains(&index) {
                            continue;
                        }
                        let bound = rectangles[index];
                        for (other, sector) in sectors.iter().enumerate() {
                            if !(0..N).all(|a| !sector[a] || rep[a]) || budgets[other].0 >= bound.0 {
                                continue;
                            }
                            let rectangle = if grown.insert(other) {
                                bound
                            } else {
                                (rectangles[other].0.max(bound.0), rectangles[other].1.max(bound.1))
                            };
                            if rectangle != rectangles[other] {
                                rectangles[other] = rectangle;
                                next[other].0 = next[other].0.max(bound.0);
                                changed = true;
                            }
                        }
                    }
                    if !changed {
                        break;
                    }
                }
            }
            // Also check scalar (`rank == 0`) leaves in sectors that have never
            // had numerator seeds (`budgets[i].1 == 0`) with `(dots, rank = 1)`
            // seeds: many dotted scalar boundary integrals reduce only through
            // linear numerator IBPs, and keeping them as masters inflates
            // subsequent derivative bases by 3-4x. Try full leaf dots first,
            // fall back to `dots <= 2`, and fall back to the dot-only check if
            // `max_equations` would be exceeded.
            let base_equations = seed_count(sectors, &budgets, &seeded).saturating_mul(templates);
            let dot_new_count = new_seed_count(sectors, &rectangles, &budgets, &seeded);
            let max_eq = options.max_equations as u128;
            let mut chosen_rank1: Option<(Budgets, usize)> = None;
            for cap in [usize::MAX, 2] {
                let (r1_rects, r1_grown) = rank1_check_rectangles(
                    sectors,
                    &budgets,
                    &index_of,
                    &seeded,
                    routes,
                    &leaf_powers,
                    cap,
                );
                if r1_grown.is_empty() {
                    break;
                }
                let r1_new_count = new_seed_count(sectors, &r1_rects, &budgets, &seeded);
                let upper_eq = base_equations.saturating_add(
                    dot_new_count.saturating_add(r1_new_count).saturating_mul(templates),
                );
                if upper_eq <= max_eq {
                    chosen_rank1 = Some((r1_rects, r1_grown.len()));
                    break;
                }
            }
            let dot_equations = base_equations.saturating_add(dot_new_count.saturating_mul(templates));
            checked = Some(HashSet::new());
            if chosen_rank1.is_some() || dot_equations <= max_eq {
                let previous: Vec<Option<(usize, usize)>> = budgets.iter().map(|b| Some(*b)).collect();
                let mut dot_seeds = self::seeds(sectors, &rectangles, Some(&previous), &seeded);
                let mut r1_seeds = Vec::new();
                let mut rank1_sectors = 0usize;
                if let Some((r1_rects, r1_count)) = chosen_rank1 {
                    rank1_sectors = r1_count;
                    r1_seeds = self::seeds(sectors, &r1_rects, Some(&previous), &seeded);
                }
                // Each seed once, and none the state has eliminated already
                // (a kept box's, say): the dot check's first.
                let mut seen: HashSet<[i16; N]> = owned
                    .as_ref()
                    .map(|state| state.seeds.iter().copied().collect())
                    .unwrap_or_default();
                dot_seeds.retain(|s| seen.insert(*s));
                r1_seeds.retain(|s| seen.insert(*s));
                let new = (dot_seeds.len() + r1_seeds.len()) as u128 * templates;
                let equations = base_equations.saturating_add(new);
                if equations <= max_eq {
                    emit(format!(
                        "envelope: checking its {} leaves one dot above each, at its own rank{} ({equations} equations, {new} new in {} sectors) before keeping any as masters",
                        leaf_powers.len(),
                        if rank1_sectors > 0 {
                            format!(" (+ rank-1 check in {rank1_sectors} scalar sectors)")
                        } else {
                            String::new()
                        },
                        grown.len().max(rank1_sectors),
                    ))?;
                    checked = Some(leaf_powers.iter().copied().collect());
                    pre_check = Some(PreCheck {
                        leaves: leaf_powers.clone(),
                        budgets: budgets.clone(),
                        outside: outside.len(),
                    });
                    budgets = next;
                    check_seeds = Some(dot_seeds);
                    rank1_seeds = r1_seeds;
                    continue;
                }
            }
            emit(format!(
                "envelope keeps no masters: its check box has {dot_equations} equations, above max_equations = {}",
                options.max_equations
            ))?;
        }
        if options.masters && checked.is_none() {
            let mut next = budgets.clone();
            let leaf_sectors: HashSet<[bool; N]> = leaf_powers.iter().map(|p| p.map(|n| n > 0)).collect();
            for (index, sector) in sectors.iter().enumerate() {
                let below = |top: &[bool; N]| (0..N).all(|a| !sector[a] || top[a]);
                if !per_sector || leaf_sectors.iter().any(below) {
                    next[index].0 += 1;
                }
            }
            if let Some(routes) = routes {
                propagate(sectors, &mut next, &routes.representative);
            }
            let equations = seed_count(sectors, &next, &seeded) * templates;
            checked = Some(HashSet::new());
            let (check_dots, _) = bounds(&next);
            if equations <= options.max_equations as u128 {
                emit(format!(
                    "envelope: checking its {} leaves against dots <= {check_dots}, rank <= {seed_rank} ({equations} equations{}) before keeping any as masters",
                    leaf_powers.len(),
                    if per_sector {
                        format!(", {} new in {} sectors", seed_count(sectors, &next, &seeded) * templates - seed_count(sectors, &budgets, &seeded) * templates, next.iter().zip(&budgets).filter(|(a, b)| a != b).count())
                    } else {
                        String::new()
                    },
                ))?;
                checked = Some(leaf_powers.iter().copied().collect());
                budgets = next;
                continue;
            }
            emit(format!(
                "envelope keeps no masters: its check box (dots <= {check_dots}, rank <= {seed_rank}) has {equations} equations, above max_equations = {}",
                options.max_equations
            ))?;
        }
        // The structural pivots, their formation and their exact replay, in
        // the rank-1 check's copy if it was taken. Its formation or replay
        // may decline (a coincidence at the modular point): the dot check's
        // box then stands, as when the copy is not taken (Review D5 L-2).
        // E9a (Fix F): a copy declined on its price (its reconstruction's
        // estimate over its limit and its exact replay over its budget or too
        // large) leaves no dot check box of at least its weighed formation
        // work and leaves to try: that box would decline alike (D0434's
        // 105-leaf rank-first box of 236 M work over 47 depths declined, and
        // its 106-leaf dot check box of 393 M work over 53 depths spent
        // 294 s more on a probe and an exact replay before it declined too).
        let mut declined_on_price: Option<(f64, usize, String)> = None;
        let (replayed_box, formed) = loop {
            let base = owned.as_ref().or(shared.as_deref()).expect("a box was eliminated");
            let modular: &IncrementalEnvelope<N> = rank1.as_ref().map_or(base, |copy| &copy.state);
            let structural = modular.structural(targets);
            #[cfg(test)]
            if modular.rank_first {
                let [mixed, ranked, routed] = modular.rank_first_audit(&structural);
                let [states, a, b, c, d] = RANK_FIRST_AUDIT.get();
                RANK_FIRST_AUDIT.set([states + 1, a + mixed, b + ranked, c + routed, d + modular.routes.len()]);
            }
            let mut formation = modular.formation(&cx, &structural)?;
            if formation.is_ok() && rank1.is_some() && rank1_fault(Rank1Fault::Formation) {
                formation = Err("a test fault".into());
            }
            if let (Some((weighed, leaves, reason)), Ok(formation)) = (&declined_on_price, &formation) {
                let dominated = reconstruct::weighed_work(modular, formation);
                if dominated >= *weighed && leaf_powers.len() >= *leaves {
                    emit(format!(
                        "envelope: the dot check's box ({} leaves, {:.0} M formation work weighed by its depths) is not tried: the rank-first box it would stand for ({leaves} leaves, {:.0} M) declined on its price",
                        leaf_powers.len(),
                        dominated / 1e6,
                        weighed / 1e6
                    ))?;
                    return Ok(Outcome::Declined(format!(
                        "{reason}; the dot check's box of {} leaves and {:.0} M weighed formation work would decline alike",
                        leaf_powers.len(),
                        dominated / 1e6
                    )));
                }
            }
            let (step, reason, priced) = match formation {
                Ok(formation) => {
                    let formed = started.elapsed();
                    let mut replay = reconstruct::exact_or_reconstructed_typed(&cx, modular, &formation, &structural, targets, runtime.memory_budget)?;
                    if replay.is_ok() && rank1.is_some() {
                        let weighed = match () {
                            () if rank1_fault(Rank1Fault::ExactPriced) => Some(0.0),
                            () if rank1_fault(Rank1Fault::ExactPricedHeavy) => Some(f64::MAX),
                            () => None,
                        };
                        if weighed.is_some() || rank1_fault(Rank1Fault::Exact) {
                            replay = Err(reconstruct::Declined {
                                reason: "a test fault".into(),
                                priced: weighed.is_some(),
                                weighed_work: weighed.or(Some(reconstruct::weighed_work(modular, &formation))),
                            });
                        }
                    }
                    match replay {
                        Ok(replayed) => break (replayed, formed),
                        Err(declined) => (
                            "exact replay",
                            declined.reason,
                            declined.weighed_work.filter(|_| declined.priced),
                        ),
                    }
                }
                Err(reason) => ("formation", reason, None),
            };
            if rank1.take().is_none() {
                return Ok(Outcome::Declined(reason));
            }
            if let Some(weighed) = priced {
                declined_on_price = Some((weighed, leaf_powers.len(), reason.clone()));
            }
            let note = rank1_note.as_mut().expect("a rank-1 copy has its note");
            let _ = write!(note, ", but its {step} declined ({reason}); the dot check stands");
            if declined_on_price.is_some() {
                note.push_str(" where its box is lighter");
            }
            emit(format!("envelope: {note}"))?;
            leaf_powers = dot_leaves.take().expect("a taken rank-1 copy kept the dot check's leaves");
            rank1_checked = None;
            outside = outside_of(&leaf_powers);
            boundary = boundary_of(&leaf_powers);
            // The dot check alone, judged as above.
            if let Some(pre) = &pre_check
                && untaken(outside.len(), pre.outside, true)
            {
                let before: HashSet<[i16; N]> = pre.leaves.iter().copied().collect();
                let masters: HashSet<[i16; N]> = leaf_powers
                    .iter()
                    .filter(|p| is_settled(p, Some(&before)) || (rect_masters.contains(*p) && before.contains(*p)))
                    .copied()
                    .collect();
                emit(format!(
                    "envelope: masters check not taken: {} leaves lie outside its box, {} lay outside the box before it; the check is undone, and {} of the {} leaves before it are kept as masters",
                    outside.len(),
                    pre.outside,
                    masters.len(),
                    pre.leaves.len(),
                ))?;
                owned
                    .as_mut()
                    .expect("a per_sector check extends its state")
                    .rollback(check_mark.take().expect("a per_sector check marks its state"));
                leaf_powers = pre.leaves.clone();
                outside = outside_in(&pre.budgets, &leaf_powers);
                boundary = boundary_in(&pre.budgets, &leaf_powers);
                verified = Some(masters);
            }
        };
        let Replayed {
            pivots: exact,
            mut guard_bases,
            rows: replayed_rows,
            depths,
            helpers,
            reconstructed,
        } = replayed_box;
        let replayed = started.elapsed();
        let base = owned.as_ref().or(shared.as_deref()).expect("a box was eliminated");
        let modular: &IncrementalEnvelope<N> = rank1.as_ref().map_or(base, |copy| &copy.state);
        let mut keyed_rules = Vec::with_capacity(exact.len());
        let mut rule_entries = 0usize;
        for (lead, (row, guards)) in exact {
            rule_entries += row.len() - 1;
            keyed_rules.push((
                RawRule {
                    target: modular.keys[lead as usize],
                    rhs: row
                        .into_iter()
                        .skip(1)
                        .map(|(id, c)| (modular.keys[id as usize], -c))
                        .collect(),
                },
                guards,
            ));
        }
        keyed_rules.sort_unstable_by_key(|(r, _)| r.target);
        let (mut rules, mut rule_guards): (Vec<_>, Vec<_>) = keyed_rules.into_iter().unzip();
        #[cfg(test)]
        RULES.with_borrow_mut(|record| {
            for rule in &rules {
                let lhs = (rule.target, NativeIntegral::numeric(rule.target).expect("a concrete target"));
                let descends = rule.rhs.iter().all(|(p, _)| {
                    let rhs = (*p, NativeIntegral::numeric(*p).expect("a concrete integral"));
                    compare(orders, false, &lhs, &rhs) == Ordering::Less
                });
                record.push((rule.target.to_vec(), rule.rhs.iter().map(|(p, _)| p.to_vec()).collect(), descends));
            }
        });
        // Inside this box, and with `masters` a leaf of the box before its
        // check as well; or, the check not taken, the leaves before it that
        // it verified.
        let mut interior: Vec<[i16; N]> = match &verified {
            Some(masters) => leaf_powers.iter().filter(|p| masters.contains(*p)).copied().collect(),
            None => leaf_powers
                .iter()
                .filter(|p| is_settled(p, rank1_checked.as_ref().or(checked.as_ref())) || rect_masters.contains(*p))
                .copied()
                .collect(),
        };
        // The bounds of the box the leaves are those of.
        let (seed_dots, seed_rank) = match (&verified, &pre_check) {
            (Some(_), Some(pre)) => bounds(&pre.budgets),
            _ => (seed_dots, seed_rank),
        };
        // The box's own elimination (the box kept for later calls); a D5b
        // copy's or a rank-first state's elimination is the rank-1 check's
        // own, in its note (Review E1 M1).
        let statistics = base.statistics;
        let operations = statistics.operations[0] + statistics.operations[1];
        let mut summary = String::new();
        let _ = write!(
            summary,
            "envelope dots <= {seed_dots}, rank <= {seed_rank}{}: {} targets, {} seeds over {} sectors, {} equations ({} entries), {} unknowns, {} pivots; {} rules ({} terms) {}; {} leaves with a nonzero coefficient, {} outside the box, {} on its face in the targets' sectors; elimination {:.1} s (route rows {:.1} s, row setup {:.1} s, pivots {:.1} s, {} row operations, {}% in parallel), {} {:.1} s",
            if per_sector { " per sector" } else { "" },
            targets.len(),
            base.seeds.len(),
            sectors.len(),
            base.rows,
            base.entries,
            base.unknowns(),
            base.table.count,
            rules.len(),
            rule_entries,
            match &reconstructed {
                Some(how) => format!("by F_p reconstruction over {replayed_rows} rows ({how})"),
                None => format!("from {replayed_rows} exact rows"),
            },
            leaf_powers.len(),
            outside.len(),
            boundary.len(),
            if per_sector {
                (started + eliminated - started_all).saturating_sub(copy_time).as_secs_f64()
            } else {
                eliminated.as_secs_f64()
            },
            base.routing.as_secs_f64(),
            base.setup.as_secs_f64(),
            base.pivoting.as_secs_f64(),
            operations,
            (100 * statistics.operations[0]).checked_div(operations).unwrap_or(0),
            if reconstructed.is_some() { "F_p reconstruction" } else { "exact rows" },
            (replayed - eliminated).saturating_sub(rank_first_time).as_secs_f64(),
        );
        let _ = write!(
            summary,
            " ({} rounds, {} pivot entries, {:.0} MB held; {} {} depths, formation {:.1} s, {} helper threads)",
            statistics.rounds,
            base.table.entries,
            base.bytes() as f64 / 1e6,
            depths,
            if reconstructed.is_some() { "formation" } else { "exact" },
            formed.saturating_sub(eliminated).saturating_sub(rank_first_time).as_secs_f64(),
            helpers,
        );
        if let Some(note) = &rank1_note {
            let _ = write!(summary, "; {note}");
        }
        if !leaf_widened.is_empty() {
            let rounds: Vec<String> = leaf_widened
                .iter()
                .map(|(seeds, before, after, checked)| {
                    format!("{seeds} seeds, {before} -> {after} leaves outside the box or on its face for the level loop, {checked} checked by their rectangles")
                })
                .collect();
            let _ = write!(summary, "; widened by leaf rectangles ({})", rounds.join("; "));
        }
        if let (Some(masters), Some(pre)) = (&verified, &pre_check) {
            let _ = write!(
                summary,
                "; masters check not taken (it left more leaves outside its box than the {} outside the box before it), {} masters it verified",
                pre.outside,
                masters.len()
            );
        }
        if routes.is_some() {
            let _ = write!(
                summary,
                "; symmetry-routed: {} of {} sectors seeded, {} routed, {} route rows, {} routed integrals without a route ({} leaves)",
                sectors.len() - routed_count,
                sectors.len(),
                routed_count,
                base.routes.len(),
                base.unrouted(),
                leaf_powers.iter().filter(|p| routed_leaf(p)).count(),
            );
            if modular.rank_first {
                let _ = write!(
                    summary,
                    "; the rank-first state: {} route rows, {} routed integrals without a route",
                    modular.routes.len(),
                    modular.unrouted(),
                );
            }
        }
        // The copy and its reservation go before the box is kept. The box is
        // kept beside the rank-first state of a taken check, rolled back to
        // before the check's dot seeds (Review E3 M2, L2), or beside the one
        // it was taken with if this call did not extend it.
        // A rank-first state without its marks (none is made: the D5b copy
        // is never rank-first) is not kept, rather than a panic (Review E4
        // L9).
        let rank_first = rank1
            .take()
            .filter(|check| check.state.rank_first)
            .and_then(|check| {
                let (boxed, checked) = check.marks?;
                let mut state = check.state;
                state.rollback(checked);
                Some(kept::RankFirst { state, boxed })
            })
            .or(kept_rank_first.take());
        // E7.4: the rank outliers over an extension of this box by their
        // rectangles ([`reduce_outliers`]), undone before the box is kept,
        // so that a later call's box holds none of their higher-rank rows;
        // the box's own rules stand either way.
        let mut left = outliers.as_ref().map_or_else(Vec::new, |o| o.left.clone());
        if per_sector
            && !left.is_empty()
            && let Some(state) = owned.as_mut()
        {
            let held: Budgets = match &solved {
                Some(solved) => solved.iter().zip(&budgets).map(|(h, b)| h.unwrap_or(*b)).collect(),
                None => budgets.clone(),
            };
            let mark = state.mark();
            let found = reduce_outliers(&cx, state, &held, &left, sectors, &seeded, routes, options.max_equations, runtime.memory_budget);
            state.rollback(mark);
            match found? {
                Ok(found) => {
                    merge_rules(
                        (&mut rules, &mut rule_guards, &mut guard_bases),
                        (found.rules, found.rule_guards, found.guard_bases),
                        orders,
                    );
                    #[allow(unused_mut)]
                    let mut known: HashSet<[i16; N]> = leaf_powers.iter().copied().collect();
                    let outside: Vec<[i16; N]> = found.leaves.iter().filter(|l| !known.contains(*l)).copied().collect();
                    #[cfg(test)]
                    BOX_LEAF_EXTRA.with_borrow(|extra| {
                        for p in extra.iter().filter_map(|p| <[i16; N]>::try_from(p.as_slice()).ok()) {
                            if known.insert(p) {
                                leaf_powers.push(p);
                                interior.push(p);
                            }
                        }
                    });
                    leaf_powers.extend(&outside);
                    left.retain(|t| !found.reached.contains(t));
                    let note = format!("{}, {} of them not the box's", found.note, outside.len());
                    emit(format!("envelope: {note}{}", weight_histogram(&outside)))?;
                    let _ = write!(summary, "; {note}");
                    // The outlier's leaves outside the box or on its face, at
                    // most its rank, are settled inside the box by leaf
                    // rectangles of their own ([`settle_outlier_leaves`]),
                    // judged by the bounds its own leaves are, instead of the
                    // level loop's sector searches.
                    let judge: &Budgets = match (&verified, &pre_check) {
                        (Some(_), Some(pre)) => &pre.budgets,
                        _ => &budgets,
                    };
                    #[allow(unused_mut)]
                    let mut goal: Vec<[i16; N]> = outside
                        .iter()
                        .filter(|p| !routed_leaf(p) && weight(p).2 <= seed_rank && (beyond_in(judge, p) || on_face(judge, p)))
                        .copied()
                        .collect();
                    #[cfg(test)]
                    OUTLIER_GOAL_EXTRA.with_borrow(|extra| {
                        for p in extra.iter().filter_map(|p| <[i16; N]>::try_from(p.as_slice()).ok()) {
                            if !goal.contains(&p) {
                                goal.push(p);
                            }
                        }
                    });
                    if !goal.is_empty() && !outlier_leaves_unsettled() {
                        let mark = state.mark();
                        let settling = settle_outlier_leaves(
                            &cx,
                            state,
                            sectors,
                            judge,
                            &held,
                            &index_of,
                            &seeded,
                            routes,
                            &goal,
                            &known,
                            &wanted,
                            seed_rank,
                            options.max_equations,
                            options.masters,
                            runtime.memory_budget,
                        );
                        state.rollback(mark);
                        match settling? {
                            Ok(settled) => {
                                // Every pivot the rules reduce: the outliers'
                                // leaves, and any leaf of the box their rows
                                // reduce on the way (exact, below it in the
                                // order), which is then not a leaf. No leaf of
                                // the box the extended box's rows reduce is a
                                // presumed master, whether it has a rule (the
                                // exact replay's) or not (F_p's), so both give
                                // the same masters (Review E7 M2).
                                let ruled: HashSet<[i16; N]> = settled.rules.iter().map(|r| r.target).collect();
                                #[cfg(test)]
                                let merged: Vec<Vec<i16>> = ruled.iter().map(|p| p.to_vec()).collect();
                                merge_rules(
                                    (&mut rules, &mut rule_guards, &mut guard_bases),
                                    (settled.rules, settled.rule_guards, settled.guard_bases),
                                    orders,
                                );
                                leaf_powers.retain(|p| !ruled.contains(p));
                                interior.retain(|p| !ruled.contains(p) && !settled.pivoted.contains(p));
                                let have: HashSet<[i16; N]> = leaf_powers.iter().copied().collect();
                                leaf_powers.extend(settled.leaves.iter().filter(|p| !have.contains(*p)));
                                if options.masters {
                                    interior.extend(settled.checked.iter().filter(|p| !ruled.contains(*p)).copied());
                                }
                                #[cfg(test)]
                                SETTLED.with_borrow_mut(|record| {
                                    let sorted = |mut v: Vec<Vec<i16>>| {
                                        v.sort_unstable();
                                        v
                                    };
                                    *record = Some([
                                        sorted(merged),
                                        sorted(settled.pivoted.iter().map(|p| p.to_vec()).collect()),
                                        sorted(settled.checked.iter().map(|p| p.to_vec()).collect()),
                                        sorted(interior.iter().map(|p| p.to_vec()).collect()),
                                        sorted(leaf_powers.iter().map(|p| p.to_vec()).collect()),
                                    ]);
                                });
                                let level: Vec<[i16; N]> = settled
                                    .leaves
                                    .iter()
                                    .filter(|p| !known.contains(*p) && !settled.checked.contains(*p))
                                    .copied()
                                    .collect();
                                emit(format!("envelope: {}{}", settled.note, weight_histogram(&level)))?;
                                let _ = write!(summary, "; {}", settled.note);
                            }
                            Err(reason) => {
                                emit(format!(
                                    "envelope: the outliers' {} leaves outside the box or on its face are not settled inside it ({reason}); they go to the level loop",
                                    goal.len()
                                ))?;
                            }
                        }
                    }
                }
                Err(reason) => {
                    emit(format!(
                        "envelope: the outliers' extension of the box declined ({reason}); {} targets of rank {} and more go to the level loop",
                        left.len(),
                        left.iter().map(|t| weight(t).2).min().unwrap_or(0),
                    ))?;
                }
            }
        }
        if let Some(outliers) = &outliers
            && !left.is_empty()
        {
            let _ = write!(
                summary,
                "; {} targets of rank {} and more left to the level loop (the box of every target has {} equations)",
                left.len(),
                left.iter().map(|t| weight(t).2).min().unwrap_or(0),
                outliers.full
            );
        }
        if per_sector && let Some(state) = owned.take() {
            // The bounds the state holds whole (a leaf check adds seeds
            // outside them, which a later extension may meet again).
            let held: Budgets = match &solved {
                Some(solved) => solved
                    .iter()
                    .map(|h| h.expect("every sector of a solved per_sector box has a bound"))
                    .collect(),
                None => budgets.clone(),
            };
            kept::store(family, sectors.to_vec(), held, true, Arc::new(state), rank_first, runtime.kept_bytes);
        }
        for (budgets, state) in unkept {
            kept::store(family, sectors.to_vec(), budgets, false, state, None, runtime.kept_bytes);
        }
        return Ok(Outcome::Reduced {
            batch: RawBatch {
                rules,
                residuals: Vec::new(),
            },
            guard_bases,
            rule_guards,
            leaves: leaf_powers,
            interior,
            left,
            summary,
        });
    }
}

// ---------------------------------------------------------------------------
// One sector search of the level loop.

/// Seeds of one single-sector search: the union, over the cases, of every
/// integral within signed-L1 distance `max_depth` of the case, whose numeric
/// indices keep their side of zero (`n >= 1` or `n <= 0`), with the `frozen`
/// axes left alone. This is the seed set RustRed's `solve_numeric_cases`
/// visits when no case is solved early (`Seeds`, without two-sided axes),
/// in first-met order over the cases as given.
pub(super) fn sector_seeds<const N: usize>(cases: &[[i16; N]], max_depth: u32, frozen: [bool; N]) -> Vec<[i16; N]> {
    fn go<const N: usize>(
        axis: usize,
        left: i32,
        current: &mut [i16; N],
        frozen: &[bool; N],
        seen: &mut HashSet<[i16; N]>,
        out: &mut Vec<[i16; N]>,
    ) {
        if axis == N {
            if seen.insert(*current) {
                out.push(*current);
            }
            return;
        }
        if frozen[axis] {
            go(axis + 1, left, current, frozen, seen, out);
            return;
        }
        let initial = current[axis];
        for delta in -left..=left {
            let value = i32::from(initial) + delta;
            if (value > 0) != (initial > 0) || i16::try_from(value).is_err() {
                continue;
            }
            current[axis] = value as i16;
            go(axis + 1, left - delta.abs(), current, frozen, seen, out);
        }
        current[axis] = initial;
    }
    let depth = i32::try_from(max_depth).unwrap_or(i32::MAX);
    let (mut seen, mut out) = (HashSet::new(), Vec::new());
    for case in cases {
        let mut current = *case;
        go(0, depth, &mut current, &frozen, &mut seen, &mut out);
    }
    out
}

/// Single-sector searches with at least this many rows (seeds times source
/// rows) are solved by [`reduce_sector`] instead of RustRed's sequential
/// search. The level loop of the four-loop graphs D186 and D187 searches at
/// most 15,456 rows at a time; five-loop boundary sectors search 42,000 to
/// 62,000 rows for minutes each.
pub(super) const SECTOR_ROWS: usize = 16_384;
/// A single-sector search eliminates in parallel rounds from this many rows.
const SECTOR_PARALLEL_ROWS: usize = 4_096;

/// A stepped sector search eliminates its seeds in steps of at least this
/// many rows, and of at least as many rows as it eliminated before.
const SECTOR_STEP_ROWS: usize = 16_384;

/// A sector search counts the overlaps of its unreached cases' balls
/// ([`SectorSearch::overlapping`]) only for at most this many cases (Review
/// E5 L4): the count takes every case's ball of radius `max_depth` and
/// compares them pairwise, which on a large batch would take longer than
/// the search.
const OVERLAP_CASES: usize = 64;

#[cfg(test)]
thread_local! {
    /// Test switch: [`reduce_sector`] eliminates every seed in one step, as
    /// before it stepped by depth.
    pub(super) static UNSTEPPED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Test switch: [`OVERLAP_CASES`] on this thread.
    pub(super) static TEST_OVERLAP_CASES: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

fn overlap_cases() -> usize {
    #[cfg(test)]
    if let Some(cases) = TEST_OVERLAP_CASES.with(std::cell::Cell::get) {
        return cases;
    }
    OVERLAP_CASES
}

#[cfg(test)]
fn unstepped() -> bool {
    UNSTEPPED.with(std::cell::Cell::get)
}

#[cfg(not(test))]
fn unstepped() -> bool {
    false
}

/// What [`reduce_sector`] found: the rules of the cases it reached and the
/// others as residuals (in the order of the cases), and the statistics of a
/// `SectorReduced` event.
pub(super) struct SectorSearch<const N: usize> {
    pub batch: RawBatch<N>,
    /// The seeds and rows of the whole search, the union of the cases' balls
    /// of radius `max_depth`, as the level loop screened it.
    pub seeds: usize,
    pub rows: usize,
    /// The seeds and rows it took (instantiated): fewer when every case was
    /// reached before the last ball, or when cases were reached and others
    /// not. The summary reports them; tests read them.
    #[cfg_attr(not(test), allow(dead_code))]
    pub taken_seeds: usize,
    #[cfg_attr(not(test), allow(dead_code))]
    pub taken_rows: usize,
    /// The seeds it took (tests).
    #[cfg(test)]
    pub taken: HashSet<[i16; N]>,
    /// The radius at which every case was reached; `None` when cases were
    /// unreached at `max_depth`: each of them had its own ball of radius
    /// `max_depth` taken whole, and the search took every seed when it
    /// reached no case.
    #[cfg_attr(not(test), allow(dead_code))]
    pub depth: Option<u32>,
    /// The extensions of its elimination.
    #[cfg_attr(not(test), allow(dead_code))]
    pub steps: usize,
    /// Pivots in the reached cases' tails whose columns already have a rule
    /// in the level loop (`has_rule`): their rules are not emitted again,
    /// so the batch depends on those rules (Review E3 M3).
    pub ruled: usize,
    /// Cases left unreached whose ball shares seeds with the ball of a case
    /// the search did not take whole (Review E4 L6): the union of the balls,
    /// which RustRed's search shares across its cases, might reach them, so
    /// they may be extra masters. None when not counted: more than
    /// [`OVERLAP_CASES`] cases (Review E5 L4).
    #[cfg_attr(not(test), allow(dead_code))]
    pub overlapping: Option<usize>,
    pub exact_trace_rows: usize,
    pub elapsed: Duration,
    pub exact: Duration,
    pub summary: String,
}

/// One search of the level loop over a single sector, in parallel: the rows
/// of every source row at the seeds of [`sector_seeds`] (seeds only in
/// `sector`, so its subsectors' integrals stay unknowns of lower order) are
/// eliminated modulo a prime at a fixed point, harder integrals first in the
/// sector solver's `order`, which orders every column. A case is reached
/// when it is the lead of a pivot. In the fixed column order the leads of an
/// echelon form are the leading columns of the row space, so they grow with
/// the rows: the row space of every seed holds that of every seed RustRed's
/// search visits (its preconditioned basis rows are combinations of the
/// source rows at the same seed), and a case not reached with every seed is
/// not reached by that search either. When no case is reached the outcome is
/// therefore RustRed's: every case a residual, with no exact work at all.
///
/// The search steps by depth, in one elimination: radius `0, 1, ...,
/// max_depth` around the cases not reached yet, each case's new seeds in the
/// order of the cases, in steps of at least [`SECTOR_STEP_ROWS`] rows and at
/// least as many rows as it eliminated before (and at the end of each
/// radius). It stops as soon as every case is reached: a pivot is an exact
/// relation of the rows it was formed from, whatever rows come later. A case
/// still unreached at `max_depth` has had every seed of its own ball of
/// radius `max_depth` taken, so it is a residual of RustRed's search of that
/// case alone (its ball's rows hold that search's), and the search stops
/// there: it does not take the rest of `seeds`, the other cases' balls. A
/// case that only another case's ball would reach is then left as a
/// residual that the one-step search (and RustRed's, which shares one system
/// across its cases) reaches: an extra master, which the level loop keeps
/// (a larger basis, still exact). Unreached cases whose balls overlap the
/// ball of a case not taken whole are counted
/// ([`SectorSearch::overlapping`], for at most [`OVERLAP_CASES`] cases) and
/// the summary says so (Review E4 L6, E5 L4).
/// On `D2603` the 8 searches that took the
/// union after a case was left unreached spent 1,245.8 s eliminating and
/// reached no further case. When no case is reached, every case's whole
/// ball is taken, that is every seed, so the outcome is RustRed's (every
/// case a residual, as the batch memo's rule-free subset certificate
/// requires). Each step drops the rows whose lead is easier than every case
/// not yet reached (RustRed's cutoff): such a row and every combination with
/// it stay easier than those cases, so the leads at those cases or harder
/// are those of the other rows, and leads once formed stay.
///
/// The pivots of the reached cases, and of the pivots of the cases' sector
/// in their tails (recursively, see below), and every pivot their formation
/// used, are then eliminated exactly along their modular formation (as an
/// envelope's), and each must match its modular image; the rule of a case
/// is its exact monic pivot row, which descends in `order`. A tail pivot at
/// a column that already has a rule in the level loop (`has_rule`) is not
/// followed: the level loop substitutes its own rule there, and emitting
/// another would replace it (and clear its frontier cache) and replay that
/// pivot's whole formation for nothing (Review E3 M3: a 117-depth, 106.8 s
/// replay on `D2603`). `Err` declines
/// (a row leaves `sector`'s nonzero subsectors, or the exact replay
/// disagrees): the caller then runs RustRed's own search.
///
/// `cases` must be in RustRed's order (decreasing indices, no repeats) and
/// in `sector`; `seeds` are their [`sector_seeds`] of radius `max_depth`
/// with the `frozen` axes left alone.
#[allow(clippy::too_many_arguments)]
pub(super) fn reduce_sector<const N: usize>(
    sources: &SourceSystem<N>,
    order: &IntegralOrder<N>,
    cases: &[[i16; N]],
    seeds: Vec<[i16; N]>,
    max_depth: u32,
    frozen: [bool; N],
    zero: &[[bool; N]],
    has_rule: &dyn Fn(&[i16; N]) -> bool,
    runtime: &Runtime<'_>,
    emit: &(dyn Fn(String) -> Result<()> + Sync),
) -> Result<std::result::Result<SectorSearch<N>, String>> {
    let started = Instant::now();
    let numeric = cases
        .iter()
        .map(|c| NativeIntegral::numeric(*c).map(|i| (*c, i)))
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(super::native_error)?;
    // The easiest case not reached yet: the cutoff of the next step.
    let easiest = |unreached: &[bool]| {
        numeric
            .iter()
            .zip(unreached)
            .filter(|(_, u)| **u)
            .map(|(c, _)| c)
            .max_by(|a, b| order.compare(&a.1, &b.1))
            .map(|(c, _)| *c)
    };
    let mut unreached = vec![true; cases.len()];
    let Some(cutoff) = easiest(&unreached) else {
        return Ok(Err("no cases".into()));
    };
    let sectors = sectors(cases, zero);
    // One order for every column: that of the sector's solver.
    let orders: HashMap<[bool; N], IntegralOrder<N>> = sectors.iter().map(|s| (*s, order.clone())).collect();
    let mut cx = Context {
        sources,
        rows: Rows {
            templates: templates(sources),
            indices: *sources.index_variables(),
            sectors: sectors.iter().copied().collect(),
            zero: zero.iter().copied().collect(),
        },
        orders: &orders,
        check: runtime.check,
        parallel: runtime.parallel,
        workers: runtime.workers,
        govern: runtime.govern,
        routes: None,
        max_routes: 0,
        cutoff: Some(cutoff),
        parallel_rows: SECTOR_PARALLEL_ROWS,
        stage: emit,
    };
    let templates = cx.rows.templates.len();
    let seed_count = seeds.len();
    let rows = seed_count * templates;
    let mut state = IncrementalEnvelope::new(point(sources));
    let mut taken: HashSet<[i16; N]> = HashSet::new();
    let mut steps = 0usize;
    // Eliminate `batch` with the cutoff of the cases not reached yet; then
    // mark the cases it reached. `Ok(Ok(true))`: every case is reached.
    let mut step = |state: &mut IncrementalEnvelope<N>,
                    unreached: &mut Vec<bool>,
                    batch: Vec<[i16; N]>|
     -> Result<std::result::Result<bool, String>> {
        cx.cutoff = easiest(unreached);
        steps += 1;
        if let Err(reason) = state.extend(&cx, batch, &[])? {
            return Ok(Err(reason));
        }
        for (case, unreached) in cases.iter().zip(unreached.iter_mut()) {
            *unreached &= !state.ids.get(case).is_some_and(|&lead| state.table.has(lead));
        }
        Ok(Ok(!unreached.contains(&true)))
    };
    let mut depth = None;
    if unstepped() {
        // Test switch: every seed in one step, as before the search stepped.
        let every: Vec<[i16; N]> = seeds.iter().filter(|s| taken.insert(**s)).copied().collect();
        if !every.is_empty()
            && let Err(reason) = step(&mut state, &mut unreached, every)?
        {
            return Ok(Err(reason));
        }
    } else {
        'radii: for radius in 0..=max_depth {
            let mut batch = Vec::new();
            for (index, case) in cases.iter().enumerate() {
                if !unreached[index] {
                    continue;
                }
                batch.extend(sector_seeds(&[*case], radius, frozen).into_iter().filter(|s| taken.insert(*s)));
                let last = !unreached[index + 1..].contains(&true);
                if batch.is_empty() || (!last && batch.len() * templates < SECTOR_STEP_ROWS.max(state.rows)) {
                    continue;
                }
                match step(&mut state, &mut unreached, std::mem::take(&mut batch))? {
                    Ok(true) => {
                        depth = Some(radius);
                        break 'radii;
                    }
                    Ok(false) => {}
                    Err(reason) => return Ok(Err(reason)),
                }
            }
        }
    }
    // Cases still unreached had their own balls of radius `max_depth` taken
    // whole: residuals. A search that reached none took every seed.
    let left = unreached.iter().filter(|u| **u).count();
    debug_assert!(left < cases.len() || taken.len() == seed_count, "a search that reaches no case takes every seed");
    let (taken_seeds, taken_rows) = (taken.len(), taken.len() * templates);
    // Review E4 L6: an unreached case whose ball shares seeds with the ball
    // of a case not taken whole (here: the search reached some case and
    // stopped before the union) is one the union might reach, as RustRed's
    // search could, which shares one system across its cases; counted and
    // reported, so that a run shows whether stopping before the union left
    // a case only another case's ball reaches (an extra master, still
    // exact). A search that reached no case took every seed. Not counted
    // for more than OVERLAP_CASES cases (Review E5 L4: every case's ball,
    // compared pairwise).
    let overlapping = if left > 0 && left < cases.len() && !unstepped() {
        (cases.len() <= overlap_cases()).then(|| {
            let balls: Vec<HashSet<[i16; N]>> = cases
                .iter()
                .map(|c| sector_seeds(&[*c], max_depth, frozen).into_iter().collect())
                .collect();
            let whole: Vec<bool> = balls.iter().map(|b| b.iter().all(|s| taken.contains(s))).collect();
            (0..cases.len())
                .filter(|&r| unreached[r])
                .filter(|&r| (0..cases.len()).any(|c| c != r && !whole[c] && !balls[r].is_disjoint(&balls[c])))
                .count()
        })
    } else {
        Some(0)
    };
    #[cfg(test)]
    let taken_set = taken.clone();
    drop(taken);
    let eliminated = started.elapsed();
    let residuals: Vec<[i16; N]> = cases.iter().zip(&unreached).filter(|(_, u)| **u).map(|(c, _)| *c).collect();
    let hits = cases.len() - residuals.len();
    let statistics = state.statistics;
    let operations = statistics.operations[0] + statistics.operations[1];
    let stepped = match depth {
        Some(radius) => format!(
            "{taken_seeds} seeds and {taken_rows} rows taken in {steps} steps, every case reached at radius {radius} of {max_depth}, "
        ),
        None if !unstepped() => format!(
            "{taken_seeds} seeds and {taken_rows} rows taken in {steps} steps, {left} cases unreached with their own balls of radius {max_depth} taken, "
        ),
        None => String::new(),
    };
    let mut summary = format!(
        "parallel sector search: {} cases, {} seeds, {} rows ({stepped}{} eliminated, {} unknowns, {} pivots, {} row operations, {}% in parallel), {} cases reached; elimination {:.2} s",
        cases.len(),
        seed_count,
        rows,
        state.rows,
        state.unknowns(),
        state.table.count,
        operations,
        (100 * statistics.operations[0]).checked_div(operations).unwrap_or(0),
        hits,
        eliminated.as_secs_f64(),
    );
    match overlapping {
        Some(0) => {}
        Some(overlapping) => {
            let _ = write!(
                summary,
                ", {overlapping} of the {left} unreached cases' balls overlap the ball of a case not taken whole (the union might reach them)"
            );
        }
        None => {
            let _ = write!(
                summary,
                ", the overlaps of the {left} unreached cases' balls not counted (more than {} cases)",
                overlap_cases()
            );
        }
    }
    let searched = |batch: RawBatch<N>, ruled: usize, exact_trace_rows: usize, exact: Duration, summary: String| SectorSearch {
        batch,
        seeds: seed_count,
        rows,
        taken_seeds,
        taken_rows,
        #[cfg(test)]
        taken: taken_set,
        depth,
        steps,
        ruled,
        overlapping,
        exact_trace_rows,
        elapsed: started.elapsed(),
        exact,
        summary,
    };
    if hits == 0 {
        return Ok(Ok(searched(
            RawBatch {
                rules: Vec::new(),
                residuals,
            },
            0,
            0,
            Duration::ZERO,
            summary,
        )));
    }
    // The reached cases and, through their pivot tails, every pivot of the
    // cases' sector they lead to: a pivot row is reduced only at its lead,
    // so its tail may hold integrals the elimination has pivots for (which
    // ones depends on the rows taken), and the rules of those pivots make
    // the leaves of every case the columns without a pivot, as RustRed's
    // back-substituted rules. Subsector pivots stay leaves (searched with
    // their own sector's order): this order is the cases' sector's. A tail
    // column that already has a rule in the level loop is no leaf either:
    // its pivot is not followed (`ruled`, Review E3 M3).
    let sector = cases[0].map(|n| n > 0);
    let mut structural = vec![false; state.unknowns()];
    let mut ruled = vec![false; state.unknowns()];
    let mut stack: Vec<u32> = cases
        .iter()
        .zip(&unreached)
        .filter(|(_, u)| !**u)
        .map(|(case, _)| state.ids[case])
        .collect();
    while let Some(node) = stack.pop() {
        if std::mem::replace(&mut structural[node as usize], true) {
            continue;
        }
        if let Some((columns, _)) = state.table.get(node) {
            for &c in &columns[1..] {
                let column = c as usize;
                if structural[column] || ruled[column] || !state.table.has(c) || state.keys[column].map(|n| n > 0) != sector {
                    continue;
                }
                if has_rule(&state.keys[column]) {
                    ruled[column] = true;
                } else {
                    stack.push(c);
                }
            }
        }
    }
    let ruled = ruled.iter().filter(|r| **r).count();
    let exact_started = Instant::now();
    let formation = match state.formation(&cx, &structural)? {
        Ok(formation) => formation,
        Err(reason) => return Ok(Err(reason)),
    };
    let reached: Vec<[i16; N]> = cases
        .iter()
        .zip(&unreached)
        .filter(|(_, u)| !**u)
        .map(|(case, _)| *case)
        .collect();
    let Replayed {
        pivots,
        rows: replayed,
        depths,
        reconstructed,
        ..
    } = match reconstruct::exact_or_reconstructed_with_guards(
        &cx,
        &state,
        &formation,
        &structural,
        &reached,
        runtime.memory_budget,
        false,
    )? {
        Ok(replayed) => replayed,
        Err(reason) => return Ok(Err(reason)),
    };
    let exact = exact_started.elapsed();
    let mut rules: Vec<RawRule<N>> = pivots
        .into_iter()
        .map(|(lead, (row, _))| RawRule {
            target: state.keys[lead as usize],
            rhs: row
                .into_iter()
                .skip(1)
                .map(|(id, c)| (state.keys[id as usize], -c))
                .collect(),
        })
        .collect();
    // The cases' in their order, then the pivots of their tails in column
    // order.
    let position: HashMap<[i16; N], usize> = cases.iter().enumerate().map(|(i, c)| (*c, i)).collect();
    rules.sort_by_key(|r| position.get(&r.target).copied().unwrap_or(usize::MAX));
    if ruled > 0 {
        let _ = write!(summary, ", {ruled} tail pivots left to the level loop's rules");
    }
    match &reconstructed {
        Some(how) => {
            let _ = write!(
                summary,
                ", {} rules by F_p reconstruction ({how}) in {:.2} s ({replayed} rows, {depths} depths)",
                rules.len(),
                exact.as_secs_f64()
            );
        }
        None => {
            let _ = write!(summary, ", exact rows {:.2} s ({replayed} rows, {depths} depths)", exact.as_secs_f64());
        }
    }
    Ok(Ok(searched(RawBatch { rules, residuals }, ruled, replayed, exact, summary)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// One row after the other with the original merge-copy reduction: the
    /// reference for every elimination here.
    fn sequential(
        rows: &[Vec<(u32, u64)>],
        unknowns: usize,
    ) -> (Vec<Option<Vec<(u32, u64)>>>, Vec<u32>, Vec<Vec<u32>>) {
        fn reduce_row(
            pivots: &[Option<Vec<(u32, u64)>>],
            row: &mut Vec<(u32, u64)>,
            used: &mut Vec<u32>,
            scratch: &mut Vec<(u32, u64)>,
        ) -> bool {
            loop {
                let Some(&(lead, coefficient)) = row.first() else { return false };
                let Some(pivot) = &pivots[lead as usize] else { return true };
                used.push(lead);
                scratch.clear();
                let (mut i, mut j) = (1, 1);
                while i < row.len() || j < pivot.len() {
                    if j >= pivot.len() || (i < row.len() && row[i].0 < pivot[j].0) {
                        scratch.push(row[i]);
                        i += 1;
                    } else if i >= row.len() || pivot[j].0 < row[i].0 {
                        scratch.push((pivot[j].0, sub(0, mul(coefficient, pivot[j].1))));
                        j += 1;
                    } else {
                        let v = sub(row[i].1, mul(coefficient, pivot[j].1));
                        if v != 0 {
                            scratch.push((row[i].0, v));
                        }
                        i += 1;
                        j += 1;
                    }
                }
                std::mem::swap(row, scratch);
            }
        }
        let mut pivots: Vec<Option<Vec<(u32, u64)>>> = vec![None; unknowns];
        let mut row_of_pivot = vec![u32::MAX; unknowns];
        let mut formation: Vec<Vec<u32>> = vec![Vec::new(); unknowns];
        let mut scratch = Vec::new();
        for (index, row) in rows.iter().enumerate() {
            let (mut row, mut used) = (row.clone(), Vec::new());
            if reduce_row(&pivots, &mut row, &mut used, &mut scratch) {
                let (lead, scale) = (row[0].0, inv(row[0].1));
                row.iter_mut().for_each(|e| e.1 = mul(e.1, scale));
                formation[lead as usize] = used;
                row_of_pivot[lead as usize] = index as u32;
                pivots[lead as usize] = Some(row);
            }
        }
        (pivots, row_of_pivot, formation)
    }

    fn random(seed: u64) -> impl FnMut() -> u64 {
        let mut state = seed;
        move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        }
    }

    fn sort_rows(rows: &mut [Vec<(u32, u64)>]) {
        rows.sort_by(|a, b| b[0].0.cmp(&a[0].0).then(a.len().cmp(&b.len())));
    }

    /// Windows from one row to all, in order and in parallel rounds on
    /// `threads`: pivots and their row indices bit-identical to the
    /// sequential merge-copy elimination, and each pivot's formation
    /// recomputed against the final table equal to the one it had.
    fn check_windows(rows: &[Vec<(u32, u64)>], unknowns: usize, windows: &[usize], threads: Parallel<'_>) {
        let (pivots, row_of_pivot, formation) = sequential(rows, unknowns);
        let (table, rop, _) = echelon(rows.to_vec(), unknowns, rows.len().max(1), None);
        assert_eq!(table.rows(), pivots, "in order");
        assert_eq!(rop, row_of_pivot, "in order");
        for &window in windows {
            let window = window.clamp(1, rows.len().max(1));
            let (table, rop, statistics) = echelon(rows.to_vec(), unknowns, window, Some(threads));
            assert_eq!(table.rows(), pivots, "window {window}");
            assert_eq!(rop, row_of_pivot, "window {window}");
            assert!(statistics.rounds >= rows.len().div_ceil(window), "window {window}");
        }
        // Formation, recomputed: reduce each pivot's row again up to its lead.
        let mut acc = Accumulator::new(unknowns);
        for (lead, &index) in row_of_pivot.iter().enumerate() {
            if index == u32::MAX {
                continue;
            }
            let mut row = rows[index as usize].clone();
            let mut used = Vec::new();
            reduce_row(&table, &mut acc, &mut row, Some(&mut used), Some(lead as u32));
            assert_eq!(row[0].0, lead as u32);
            assert_eq!(used, formation[lead], "formation of {lead}");
        }
    }

    #[test]
    fn the_sectors_are_the_nonzero_subsectors_of_the_maximal_target_sectors() {
        let zero = [[false, false, false], [true, false, false]];
        let targets = [[1, 1, 0], [2, 1, 0], [0, 1, 0]];
        let sectors = sectors(&targets, &zero);
        assert_eq!(sectors, vec![[false, true, false], [true, true, false]]);
    }

    #[test]
    fn the_seed_count_matches_the_enumerated_seeds() {
        let sectors = [[true, true, false, false], [false, true, false, false]];
        for (dots, rank) in [(0, 0), (1, 0), (1, 1), (2, 1)] {
            let budgets = vec![(dots, rank); 2];
            assert_eq!(
                seeds(&sectors, &budgets, None, &[true; 2]).len() as u128,
                seed_count(&sectors, &budgets, &[true; 2])
            );
            // A routed sector has no seeds.
            let only_first = seeds(&sectors, &budgets, None, &[true, false]);
            assert_eq!(only_first.len() as u128, seed_count(&sectors, &budgets, &[true, false]));
            assert!(only_first.iter().all(|s| s[0] > 0));
        }
        // Per sector, and the seeds a smaller box lacks.
        let small = vec![Some((1, 0)), Some((0, 1))];
        let large = vec![(2, 1), (1, 1)];
        let all = seeds(&sectors, &large, None, &[true; 2]);
        let new = seeds(&sectors, &large, Some(&small), &[true; 2]);
        let old = seeds(&sectors, &[(1, 0), (0, 1)], None, &[true; 2]);
        assert_eq!(all.len() as u128, seed_count(&sectors, &large, &[true; 2]));
        assert_eq!(new.len() + old.len(), all.len());
        let mut both: Vec<_> = new.iter().chain(&old).copied().collect();
        let mut all = all;
        both.sort_unstable();
        all.sort_unstable();
        assert_eq!(both, all);
    }

    /// The sectors of a routed box add each routed sector's representative
    /// and its nonzero subsectors (whose own routed members add theirs), and
    /// bounds flow from a routed sector to its representative's subsectors.
    #[test]
    fn routed_boxes_close_over_representatives_and_carry_their_bounds() {
        // Lines a, b, c: sector {a, b} is routed to {b, c}, {a} to {c}.
        let ab = [true, true, false];
        let bc = [false, true, true];
        let (a, b, c) = ([true, false, false], [false, true, false], [false, false, true]);
        let none = [false; 3];
        let base = sectors(&[[1, 1, 0]], &[none]);
        assert_eq!(base, vec![b, a, ab]);
        let representative: HashMap<[bool; 3], [bool; 3]> = [(ab, bc), (a, c)].into();
        let closed = routed_sectors(&base, &[none], &representative);
        let mut expected = vec![ab, bc, a, b, c];
        expected.sort_unstable();
        assert_eq!(closed, expected);
        assert_eq!(routed_sectors(&base, &[none], &HashMap::new()), base);
        // {a, b} carries 2 dots to {b, c}, {b} and {c}; {a} carries rank 3 to {c}.
        let mut budgets: Budgets = closed.iter().map(|_| (1, 0)).collect();
        let at = |s: [bool; 3]| closed.iter().position(|t| *t == s).unwrap();
        budgets[at(ab)] = (2, 0);
        budgets[at(a)] = (1, 3);
        propagate(&closed, &mut budgets, &representative);
        assert_eq!(budgets[at(bc)], (2, 0));
        assert_eq!(budgets[at(b)], (2, 0));
        assert_eq!(budgets[at(c)], (2, 3));
        assert_eq!(budgets[at(ab)], (2, 0));
        assert_eq!(budgets[at(a)], (1, 3));
    }

    #[test]
    fn the_accumulator_finds_columns_in_order_across_its_levels() {
        let unknowns = 300_000;
        let mut acc = Accumulator::new(unknowns);
        let mut next = random(0x1234_5678_9abc_def1);
        let mut columns: Vec<usize> = (0..2000).map(|_| (next() % unknowns as u64) as usize).collect();
        columns.extend([0, 63, 64, 4095, 4096, 262_143, 262_144, unknowns - 1]);
        for &c in &columns {
            acc.mark(c);
        }
        columns.sort_unstable();
        columns.dedup();
        let mut found = Vec::new();
        let mut at = acc.next(0);
        while let Some(c) = at {
            found.push(c);
            acc.unmark(c);
            at = acc.next(c + 1);
        }
        assert_eq!(found, columns);
        assert!(acc.next(0).is_none());
        assert!(acc.bits.iter().chain(&acc.summary).chain(&acc.top).all(|&w| w == 0));
    }

    #[test]
    fn parallel_windows_eliminate_like_one_row_after_the_other() {
        let mut next = random(0x2545_f491_4f6c_dd1d);
        let threads = |n: usize, f: &(dyn Fn(usize) + Sync)| {
            std::thread::scope(|scope| {
                for t in 0..4 {
                    scope.spawn(move || {
                        let mut i = t;
                        while i < n {
                            f(i);
                            i += 4;
                        }
                    });
                }
            });
        };
        for (unknowns, count) in [(40usize, 300usize), (120, 900), (25, 1000), (5000, 3000)] {
            let mut rows: Vec<Vec<(u32, u64)>> = (0..count)
                .map(|_| {
                    let mut columns = (0..1 + next() % 6)
                        .map(|_| (next() % unknowns as u64) as u32)
                        .collect::<Vec<_>>();
                    columns.sort_unstable();
                    columns.dedup();
                    columns.into_iter().map(|c| (c, 1 + next() % (P - 1))).collect()
                })
                .collect();
            sort_rows(&mut rows);
            check_windows(&rows, unknowns, &[1, 2, 3, 7, 16, 17, 64, 257, count / 2, count], &threads);
        }
    }

    /// A box dumped as sorted modular rows (`unknowns`, `rows`, then each row
    /// as a length and (column, value) pairs, little-endian), eliminated in
    /// parallel windows on `RUSTFLOW_ENVELOPE_BENCH_THREADS` threads and, with
    /// `RUSTFLOW_ENVELOPE_BENCH_REFERENCE`, one row after the other with the
    /// merge-copy reduction too, which it must equal bit for bit.
    #[test]
    #[ignore = "benchmark on a dumped box: RUSTFLOW_ENVELOPE_BENCH=<file>"]
    fn a_dumped_box_eliminates_like_one_row_after_the_other() {
        use rayon::prelude::*;
        let Ok(path) = std::env::var("RUSTFLOW_ENVELOPE_BENCH") else { return };
        let data = std::fs::read(&path).unwrap();
        let word = |at: &mut usize, n: usize| {
            let mut out = 0u64;
            for k in 0..n {
                out |= u64::from(data[*at + k]) << (8 * k);
            }
            *at += n;
            out
        };
        let mut at = 0;
        let unknowns = word(&mut at, 8) as usize;
        let count = word(&mut at, 8) as usize;
        let rows: Vec<Vec<(u32, u64)>> = (0..count)
            .map(|_| {
                let len = word(&mut at, 4) as usize;
                (0..len).map(|_| (word(&mut at, 4) as u32, word(&mut at, 8))).collect()
            })
            .collect();
        drop(data);
        let entries: usize = rows.iter().map(Vec::len).sum();
        eprintln!("{path}: {count} rows, {unknowns} unknowns, {entries} entries");
        let threads: usize = std::env::var("RUSTFLOW_ENVELOPE_BENCH_THREADS").ok().and_then(|t| t.parse().ok()).unwrap_or(16);
        let window: usize = std::env::var("RUSTFLOW_ENVELOPE_BENCH_WINDOW").ok().and_then(|t| t.parse().ok()).unwrap_or(PARALLEL_WINDOW);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        let parallel = |n: usize, f: &(dyn Fn(usize) + Sync)| pool.install(|| (0..n).into_par_iter().for_each(f));
        let started = Instant::now();
        let (table, row_of_pivot, statistics) = echelon(rows.clone(), unknowns, window, Some(&parallel));
        eprintln!(
            "parallel windows of {window} on {threads} threads: {:.2} s, {} pivots, {} pivot entries ({:.0} MB), {} row operations ({}% in parallel), {} rounds",
            started.elapsed().as_secs_f64(),
            table.count,
            table.entries,
            table.bytes() as f64 / 1e6,
            statistics.operations[0] + statistics.operations[1],
            100 * statistics.operations[0] / (statistics.operations[0] + statistics.operations[1]).max(1),
            statistics.rounds
        );
        let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
        eprintln!("{}", status.lines().filter(|l| l.starts_with("VmHWM") || l.starts_with("VmRSS")).collect::<Vec<_>>().join(", "));
        if std::env::var("RUSTFLOW_ENVELOPE_BENCH_SEQUENTIAL").is_ok() {
            let started = Instant::now();
            let (ordered, ordered_rows, _) = echelon(rows.clone(), unknowns, count, None);
            eprintln!("in order (sparse accumulator): {:.2} s", started.elapsed().as_secs_f64());
            assert_eq!(ordered_rows, row_of_pivot);
            assert!((0..unknowns as u32).all(|c| ordered.get(c) == table.get(c)));
        }
        if std::env::var("RUSTFLOW_ENVELOPE_BENCH_REFERENCE").is_ok() {
            let started = Instant::now();
            let (pivots, reference_rows, _) = sequential(&rows, unknowns);
            eprintln!("in order (merge-copy reference): {:.2} s", started.elapsed().as_secs_f64());
            assert_eq!(reference_rows, row_of_pivot);
            assert_eq!(table.rows(), pivots);
            eprintln!("bit-identical to the reference");
        }
    }

    #[test]
    fn large_integers_reduce_modulo_the_prime() {
        let big = &Integer::from(P as i64 + 5) * &Integer::from(1i64 << 40);
        assert_eq!(integer_mod(&big), mul(5, 1 << 40));
        assert_eq!(integer_mod(&Integer::from(-3i64)), P - 3);
    }

    #[test]
    fn parallel_windows_match_sequential_on_duplicate_leads_and_cancellations() {
        use rayon::prelude::*;
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let threads = |n: usize, f: &(dyn Fn(usize) + Sync)| {
            pool.install(|| (0..n).into_par_iter().for_each(f));
        };
        let mut next = random(0xdead_beef_cafe_f00d);
        let windows = [1, 2, 15, 16, 31, 32, 33, 64, 257, 1000, 8192];
        // 1. All rows multiples of one lead (heavy duplicate leads + exact cancellations).
        let mut multiples: Vec<Vec<(u32, u64)>> = (0..1000u64)
            .map(|i| vec![(0, 1 + i % 7), (1, 2 * (1 + i % 7)), (2, 3 * (1 + i % 7))])
            .collect();
        sort_rows(&mut multiples);
        check_windows(&multiples, 3, &windows, &threads);
        // 2. Banded random rows plus exact linear combinations that cancel mid-window.
        let unknowns = 120usize;
        let base: Vec<Vec<(u32, u64)>> = (0..600)
            .map(|_| {
                let start = next() % unknowns as u64;
                let mut cols: Vec<u32> = (0..1 + next() % 6)
                    .map(|_| ((start + next() % 12) % unknowns as u64) as u32)
                    .collect();
                cols.sort_unstable();
                cols.dedup();
                cols.into_iter().map(|k| (k, 1 + next() % 3)).collect()
            })
            .collect();
        let mut combined = base.clone();
        for _ in 0..1200 {
            let a = &base[(next() % base.len() as u64) as usize];
            let b = &base[(next() % base.len() as u64) as usize];
            let (x, y) = (1 + next() % 5, next() % 3);
            let mut m = BTreeMap::<u32, u64>::new();
            for &(k, v) in a {
                let e = m.entry(k).or_insert(0);
                *e = add(*e, mul(x, v));
            }
            for &(k, v) in b {
                let e = m.entry(k).or_insert(0);
                *e = add(*e, mul(y, v));
            }
            let r: Vec<(u32, u64)> = m.into_iter().filter(|e| e.1 != 0).collect();
            if !r.is_empty() {
                combined.push(r);
            }
        }
        sort_rows(&mut combined);
        check_windows(&combined, unknowns, &windows, &threads);
        // 3. Long chains with fill-in: each row reaches far down the order.
        let unknowns = 2000usize;
        let mut chains: Vec<Vec<(u32, u64)>> = (0..6000)
            .map(|_| {
                let lead = next() % unknowns as u64;
                let mut cols: Vec<u32> = std::iter::once(lead)
                    .chain((0..next() % 12).map(|_| lead + next() % (unknowns as u64 - lead)))
                    .map(|c| c as u32)
                    .collect();
                cols.sort_unstable();
                cols.dedup();
                cols.into_iter().map(|k| (k, 1 + next() % (P - 1))).collect()
            })
            .collect();
        sort_rows(&mut chains);
        check_windows(&chains, unknowns, &windows, &threads);
    }

    /// Two batches of rows, the second over new columns interleaved with the
    /// first's: adding the second batch to the first's echelon form, after
    /// renumbering, has the leads, the leaves and the expansion of every
    /// column onto the leaves of one elimination of all rows.
    #[test]
    fn an_incremental_echelon_has_the_leaves_and_expansions_of_one_elimination() {
        let mut next = random(0x0bad_cafe_1234_5678);
        let threads = |n: usize, f: &(dyn Fn(usize) + Sync)| (0..n).for_each(f);
        for (unknowns, first, second) in [(60usize, 50usize, 40usize), (400, 500, 300), (3000, 4000, 4000)] {
            // Columns in the final order; the first batch knows only the even ones.
            let row = |next: &mut dyn FnMut() -> u64, even: bool| -> Vec<(u32, u64)> {
                let lead = next() % unknowns as u64;
                let mut cols: Vec<u32> = std::iter::once(lead)
                    .chain((0..next() % 6).map(|_| lead + next() % (unknowns as u64 - lead)))
                    .map(|c| if even { (c & !1) as u32 } else { c as u32 })
                    .collect();
                cols.sort_unstable();
                cols.dedup();
                cols.into_iter().map(|k| (k, 1 + next() % (P - 1))).collect()
            };
            let a: Vec<_> = (0..first).map(|_| row(&mut next, true)).collect();
            let b: Vec<_> = (0..second).map(|_| row(&mut next, false)).collect();
            // From scratch over all columns.
            let mut all: Vec<_> = a.iter().chain(&b).cloned().collect();
            sort_rows(&mut all);
            let (scratch, _, _) = echelon(all, unknowns, 64, Some(&threads));
            // The first batch over the even columns (renumbered c / 2), then
            // renumbered into all columns and the second batch added.
            let half = unknowns.div_ceil(2);
            let mut a_half: Vec<_> = a.iter().map(|r| r.iter().map(|&(c, v)| (c / 2, v)).collect()).collect();
            sort_rows(&mut a_half);
            let (mut table, _, _) = echelon(a_half, half, 64, Some(&threads));
            let map: Vec<u32> = (0..half as u32).map(|c| 2 * c).collect();
            table.renumber(&map, unknowns);
            let mut b = b;
            sort_rows(&mut b);
            let accumulators = Accumulators::new(unknowns);
            let mut statistics = Statistics::default();
            for (k, window) in b.chunks(37).enumerate() {
                eliminate_window(
                    &mut table,
                    window.to_vec(),
                    k * 37,
                    &mut |_, _| {},
                    &accumulators,
                    Some(&threads),
                    &mut statistics,
                );
            }
            let leads = |t: &PivotTable| (0..unknowns as u32).filter(|&c| t.has(c)).collect::<Vec<_>>();
            assert_eq!(leads(&table), leads(&scratch));
            let mut acc = Accumulator::new(unknowns);
            for column in 0..unknowns as u32 {
                assert_eq!(
                    expand(&table, &mut acc, column),
                    expand(&scratch, &mut acc, column),
                    "column {column}"
                );
            }
        }
    }

    // -----------------------------------------------------------------
    // Review W adversarial tests.

    fn pool4() -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap()
    }

    fn assert_clean(acc: &Accumulator) {
        assert!(acc.values.iter().all(|&v| v == 0), "stale values");
        assert!(acc.bits.iter().chain(&acc.summary).chain(&acc.top).all(|&w| w == 0), "stale bits");
    }

    /// Sequential merge-copy reference that starts from given pivots.
    fn sequential_from(
        mut pivots: Vec<Option<Vec<(u32, u64)>>>,
        rows: &[Vec<(u32, u64)>],
    ) -> (Vec<Option<Vec<(u32, u64)>>>, Vec<Vec<u32>>, Vec<usize>) {
        let unknowns = pivots.len();
        let mut formation: Vec<Vec<u32>> = vec![Vec::new(); unknowns];
        let mut row_of: Vec<usize> = vec![usize::MAX; unknowns];
        for (index, row) in rows.iter().enumerate() {
            let mut row = row.clone();
            let mut used = Vec::new();
            loop {
                let Some(&(lead, c)) = row.first() else { break };
                let Some(p) = pivots[lead as usize].clone() else { break };
                used.push(lead);
                let mut m: BTreeMap<u32, u64> = row[1..].iter().copied().collect();
                for &(k, v) in &p[1..] {
                    let e = m.entry(k).or_insert(0);
                    *e = sub(*e, mul(c, v));
                }
                row = m.into_iter().filter(|e| e.1 != 0).collect();
            }
            if let Some(&(lead, c)) = row.first() {
                let s = inv(c);
                row.iter_mut().for_each(|e| e.1 = mul(e.1, s));
                pivots[lead as usize] = Some(row);
                formation[lead as usize] = used;
                row_of[lead as usize] = index;
            }
        }
        (pivots, formation, row_of)
    }

    /// (a) Boundary columns of all three accumulator levels, heavy duplicate
    /// leads and exact cancellations; and the accumulator is clean after
    /// every row (including rows stopped early and rows that vanish).
    #[test]
    fn review_w_boundary_columns_duplicate_leads_and_clean_accumulators() {
        let pool = pool4();
        let threads = |n: usize, f: &(dyn Fn(usize) + Sync)| {
            use rayon::prelude::*;
            pool.install(|| (0..n).into_par_iter().for_each(f));
        };
        let unknowns = 262_144 + 70;
        let hot: Vec<u32> = vec![
            0, 1, 62, 63, 64, 65, 127, 128, 4031, 4032, 4094, 4095, 4096, 4097, 8191, 8192, 258_047, 258_048,
            262_142, 262_143, 262_144, 262_145, (unknowns - 2) as u32, (unknowns - 1) as u32,
        ];
        let mut next = random(0x7e57_0000_aaaa_5555);
        let mut base: Vec<Vec<(u32, u64)>> = (0..700)
            .map(|_| {
                let mut cols: Vec<u32> = (0..1 + next() % 7)
                    .map(|_| if next() % 3 == 0 { (next() % unknowns as u64) as u32 } else { hot[(next() % hot.len() as u64) as usize] })
                    .collect();
                cols.sort_unstable();
                cols.dedup();
                cols.into_iter().map(|k| (k, 1 + next() % (P - 1))).collect()
            })
            .collect();
        // Exact combinations (full cancellations) and multiples (duplicate leads).
        for _ in 0..1400 {
            let a = base[(next() % 700) as usize].clone();
            let b = base[(next() % 700) as usize].clone();
            let (x, y) = (1 + next() % (P - 1), next() % 3);
            let mut m = BTreeMap::<u32, u64>::new();
            for &(k, v) in &a {
                let e = m.entry(k).or_insert(0);
                *e = add(*e, mul(x, v));
            }
            for &(k, v) in &b {
                let e = m.entry(k).or_insert(0);
                *e = add(*e, mul(y, v));
            }
            let r: Vec<(u32, u64)> = m.into_iter().filter(|e| e.1 != 0).collect();
            if !r.is_empty() {
                base.push(r);
            }
        }
        // Exact duplicates of whole rows (vanish completely).
        for i in 0..300 {
            let r = base[i].clone();
            base.push(r);
        }
        sort_rows(&mut base);
        check_windows(&base, unknowns, &[1, 2, 15, 16, 17, 31, 32, 33, 64, 1000, 4096], &threads);
        // Clean accumulator after every reduction, with and without stop.
        let (table, row_of_pivot, _) = echelon(base.clone(), unknowns, 64, Some(&threads));
        let mut acc = Accumulator::new(unknowns);
        for row in &base {
            let mut r = row.clone();
            reduce_row(&table, &mut acc, &mut r, None, None);
            assert_clean(&acc);
            // The row reduces fully: either vanishes or ends at a non-pivot.
            assert!(r.first().is_none_or(|&(l, _)| !table.has(l)) || r.is_empty());
            let mut r = row.clone();
            let stop = row.last().unwrap().0;
            reduce_row(&table, &mut acc, &mut r, Some(&mut Vec::new()), Some(stop));
            assert_clean(&acc);
        }
        for (lead, &index) in row_of_pivot.iter().enumerate() {
            if index != u32::MAX {
                let _ = expand(&table, &mut acc, lead as u32);
                assert_clean(&acc);
            }
        }
    }

    /// (b)+(d) Three incremental batches whose new columns fall before, between
    /// and after the earlier leads (renumbered twice, as `extend` does). The
    /// incremental pivots and row indices equal a sequential reference; every
    /// pivot's formation recomputed against the FINAL table equals the
    /// recorded one; every used pivot comes from an earlier row (so
    /// `exact_pivots`' depth map never misses); and replaying each origin row
    /// along its formation by depth, freeing helpers after their last use,
    /// reproduces every pivot.
    #[test]
    fn review_w_incremental_formation_and_depth_replay() {
        let pool = pool4();
        let threads = |n: usize, f: &(dyn Fn(usize) + Sync)| {
            use rayon::prelude::*;
            pool.install(|| (0..n).into_par_iter().for_each(f));
        };
        let mut next = random(0x1ee7_c0de_0f0f_9999);
        for (unknowns, sizes, window) in [
            (64usize, [60usize, 60, 60], 1usize),
            (300, [400, 300, 300], 7),
            (300, [400, 300, 300], 64),
            (4200, [3000, 3000, 3000], 33),
            (4200, [3000, 3000, 3000], 100_000),
        ] {
            // Batch k knows the columns c with class(c) <= k.
            let class = |c: u32| -> usize { match c % 4 { 0 | 3 => 0, 1 => 1, _ => 2 } };
            let mk = |next: &mut dyn FnMut() -> u64, k: usize| -> Vec<(u32, u64)> {
                loop {
                    let lead = next() % unknowns as u64;
                    let mut cols: Vec<u32> = std::iter::once(lead)
                        .chain((0..next() % 7).map(|_| lead + next() % (unknowns as u64 - lead)))
                        .map(|c| c as u32)
                        .filter(|&c| class(c) <= k)
                        .collect();
                    // Make the new batch actually touch its own new columns.
                    cols.sort_unstable();
                    cols.dedup();
                    if !cols.is_empty() {
                        return cols.into_iter().map(|c| (c, 1 + next() % (P - 1))).collect();
                    }
                }
            };
            let batches: Vec<Vec<Vec<(u32, u64)>>> = (0..3)
                .map(|k| {
                    let mut b: Vec<_> = (0..sizes[k]).map(|_| mk(&mut next, k)).collect();
                    sort_rows(&mut b);
                    b
                })
                .collect();
            // Incremental, compressed numbering per stage, renumbered as extend does.
            let known = |k: usize| -> Vec<u32> { (0..unknowns as u32).filter(|&c| class(c) <= k).collect() };
            let mut table = PivotTable::default();
            let mut row_of = vec![u32::MAX; 0];
            let mut origin_final: Vec<Vec<(u32, u64)>> = Vec::new(); // by row index, final numbering
            let mut prev_known: Vec<u32> = Vec::new();
            let mut base = 0usize;
            let mut statistics = Statistics::default();
            for k in 0..3 {
                let cols = known(k);
                let local: HashMap<u32, u32> = cols.iter().enumerate().map(|(i, &c)| (c, i as u32)).collect();
                if prev_known.is_empty() {
                    table = PivotTable::new(cols.len());
                    row_of = vec![u32::MAX; cols.len()];
                } else {
                    let map: Vec<u32> = prev_known.iter().map(|c| local[c]).collect();
                    table.renumber(&map, cols.len());
                    let mut r = vec![u32::MAX; cols.len()];
                    for (old, &to) in map.iter().enumerate() {
                        r[to as usize] = row_of[old];
                    }
                    row_of = r;
                }
                let rows_local: Vec<Vec<(u32, u64)>> =
                    batches[k].iter().map(|r| r.iter().map(|&(c, v)| (local[&c], v)).collect()).collect();
                origin_final.extend(batches[k].iter().cloned());
                let accumulators = Accumulators::new(cols.len());
                let mut start = 0;
                while start < rows_local.len() {
                    let end = (start + window).min(rows_local.len());
                    eliminate_window(
                        &mut table,
                        rows_local[start..end].to_vec(),
                        base + start,
                        &mut |lead, index| row_of[lead as usize] = index as u32,
                        &accumulators,
                        Some(&threads),
                        &mut statistics,
                    );
                    start = end;
                }
                base += rows_local.len();
                prev_known = cols;
            }
            assert_eq!(prev_known.len(), unknowns);
            // Sequential reference over all rows in the same order, final numbering.
            let all: Vec<_> = batches.iter().flatten().cloned().collect();
            let (pivots, formation, ref_row_of) = sequential_from(vec![None; unknowns], &all);
            assert_eq!(table.rows(), pivots, "pivots");
            for c in 0..unknowns {
                let a = row_of[c];
                let b = ref_row_of[c];
                assert_eq!(a == u32::MAX, b == usize::MAX);
                if a != u32::MAX {
                    assert_eq!(a as usize, b, "row of pivot {c}");
                }
            }
            // Formation recomputed against the final table.
            let mut acc = Accumulator::new(unknowns);
            let mut recomputed: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
            for lead in 0..unknowns as u32 {
                let index = row_of[lead as usize];
                if index == u32::MAX {
                    continue;
                }
                let mut row = origin_final[index as usize].clone();
                let mut used = Vec::new();
                reduce_row(&table, &mut acc, &mut row, Some(&mut used), Some(lead));
                assert_clean(&acc);
                assert_eq!(row.first().map(|e| e.0), Some(lead));
                assert_eq!(used, formation[lead as usize], "formation of {lead}");
                for &u in &used {
                    assert!(row_of[u as usize] < index, "pivot {lead} used later pivot {u}");
                }
                recomputed.insert(lead, used);
            }
            // Depth schedule with eviction, modular mirror of `exact_pivots`.
            let structural: Vec<bool> = (0..unknowns).map(|c| c % 5 == 0).collect();
            let mut order: Vec<u32> = recomputed.keys().copied().collect();
            order.sort_unstable_by_key(|&l| row_of[l as usize]);
            let mut depth: HashMap<u32, usize> = HashMap::new();
            let mut levels: Vec<Vec<u32>> = Vec::new();
            let mut uses: HashMap<u32, usize> = HashMap::new();
            for &lead in &order {
                let d = recomputed[&lead].iter().map(|u| depth[u] + 1).max().unwrap_or(0);
                depth.insert(lead, d);
                if levels.len() <= d {
                    levels.resize_with(d + 1, Vec::new);
                }
                levels[d].push(lead);
                for u in &recomputed[&lead] {
                    *uses.entry(*u).or_default() += 1;
                }
            }
            let mut live: HashMap<u32, Vec<(u32, u64)>> = HashMap::new();
            for level in &levels {
                for &lead in level {
                    let mut row = origin_final[row_of[lead as usize] as usize].clone();
                    for &u in &recomputed[&lead] {
                        assert_eq!(row[0].0, u);
                        let p = live.get(&u).expect("helper evicted too early");
                        let c = row[0].1;
                        let mut m: BTreeMap<u32, u64> = row[1..].iter().copied().collect();
                        for &(k, v) in &p[1..] {
                            let e = m.entry(k).or_insert(0);
                            *e = sub(*e, mul(c, v));
                        }
                        row = m.into_iter().filter(|e| e.1 != 0).collect();
                    }
                    assert_eq!(row[0].0, lead);
                    let s = inv(row[0].1);
                    row.iter_mut().for_each(|e| e.1 = mul(e.1, s));
                    assert_eq!(Some(&row), pivots[lead as usize].as_ref(), "replayed pivot {lead}");
                    live.insert(lead, row);
                }
                for &lead in level {
                    for u in &recomputed[&lead] {
                        let left = uses.get_mut(u).unwrap();
                        *left -= 1;
                        if *left == 0 && !structural[*u as usize] {
                            live.remove(u);
                        }
                    }
                }
            }
            eprintln!("unknowns {unknowns} window {window}: {} pivots, {} depths", recomputed.len(), levels.len());
        }
    }

    /// The kept-box cache: `find` never returns an incremental box or another
    /// family's; `take` only a box the call may extend (a subset of its
    /// sectors, in each within its bounds or at the same rank bound with at
    /// most `RAISED_DOTS` more dots) that no one else holds and `admit`
    /// admits, and removes it, with the rank-first state kept beside it.
    #[test]
    fn review_w_kept_cache_isolation() {
        // A store of the test thread's own: the tests running beside it
        // churn the process-wide one, whose 16 entries they share, and could
        // evict the boxes it stores before it finds them.
        kept::private(|| {
            let fam = |b: u8| [b; 32];
            let s1 = [true, false, false];
            let s2 = [true, true, false];
            let s3 = [false, true, true];
            // The orders of the boxes' sectors, and one sector ordered
            // differently (as a bubble permutation would).
            let plain = |s: [bool; 3]| IntegralOrder::new(s, [false; 3]);
            let orders: HashMap<[bool; 3], IntegralOrder<3>> = [s1, s2, s3].map(|s| (s, plain(s))).into();
            let mut permuted = orders.clone();
            permuted.insert(s2, plain(s2).with_permutation([1, 0, 2]).unwrap());
            assert_ne!(orders[&s2], permuted[&s2]);
            let mk = |rows: usize| {
                let mut e = IncrementalEnvelope::<3>::new(vec![1, 2, 3]);
                e.rows = rows;
                e.orders = [s1, s2].map(|s| (s, plain(s))).into();
                Arc::new(e)
            };
            let cap = kept::KEPT_BYTES;
            kept::store(fam(201), vec![s1, s2], vec![(1, 0), (1, 0)], false, mk(10), None, cap);
            kept::store(fam(202), vec![s1, s2], vec![(1, 0), (1, 0)], true, mk(20), None, cap);
            // Other family / other bounds / other sectors / incremental: no hit.
            assert!(kept::find::<3>(&fam(203), &[s1, s2], &vec![(1, 0), (1, 0)], &orders).is_none());
            assert!(kept::find::<3>(&fam(201), &[s1, s2], &vec![(2, 0), (1, 0)], &orders).is_none());
            assert!(kept::find::<3>(&fam(201), &[s1], &vec![(1, 0)], &orders).is_none());
            assert!(kept::find::<3>(&fam(202), &[s1, s2], &vec![(1, 0), (1, 0)], &orders).is_none());
            // Another N never matches.
            assert!(kept::find::<4>(&fam(201), &[[true, false, false, false]], &vec![(1, 0)], &HashMap::new()).is_none());
            // Review W B1: a sector ordered differently never matches.
            assert!(kept::find::<3>(&fam(201), &[s1, s2], &vec![(1, 0), (1, 0)], &permuted).is_none());
            let any = |_: &[[bool; 3]], _: &Budgets, _: usize, _: usize| true;
            assert!(kept::take::<3>(&fam(201), &[s1, s2, s3], &vec![(2, 0), (2, 0), (2, 0)], &permuted, any).is_none());
            assert!(kept::take::<3>(&fam(202), &[s1, s2], &vec![(1, 0), (1, 0)], &permuted, any).is_none());
            let held = kept::find::<3>(&fam(201), &[s1, s2], &vec![(1, 0), (1, 0)], &orders).expect("same box");
            // Held elsewhere: not taken.
            assert!(kept::take::<3>(&fam(201), &[s1, s2, s3], &vec![(2, 0), (2, 0), (2, 0)], &orders, any).is_none());
            drop(held);
            // More dots than the call's at another rank bound: not taken (the
            // raised dots would bring seeds at the call's rank).
            assert!(kept::take::<3>(&fam(201), &[s1, s2, s3], &vec![(2, 1), (0, 1), (2, 0)], &orders, any).is_none());
            // A sector the call lacks: not taken.
            assert!(kept::take::<3>(&fam(201), &[s2, s3], &vec![(2, 0), (2, 0)], &orders, any).is_none());
            // Refused by the call (its box would exceed `max_equations`, say).
            assert!(kept::take::<3>(&fam(201), &[s1, s2, s3], &vec![(2, 0), (2, 0), (2, 0)], &orders, |_, _, _, _| false).is_none());
            // More dots at the same rank bound, up to `RAISED_DOTS`: taken, with
            // the box's own bounds.
            let (state, sectors, budgets, rank_first) = kept::take::<3>(&fam(201), &[s1, s2, s3], &vec![(0, 0), (2, 0), (2, 0)], &orders, any)
                .expect("one more dot at rank 0");
            assert_eq!(state.rows, 10);
            assert!(rank_first.is_none());
            assert_eq!(sectors, vec![s1, s2]);
            assert_eq!(budgets, vec![(1, 0), (1, 0)]);
            // Taken out: gone.
            assert!(kept::find::<3>(&fam(201), &[s1, s2], &vec![(1, 0), (1, 0)], &orders).is_none());
            // Incremental boxes may be taken (largest first).
            let (state, ..) = kept::take::<3>(&fam(202), &[s1, s2], &vec![(1, 0), (1, 0)], &orders, any).expect("incremental inside");
            assert_eq!(state.rows, 20);
            // A box's rank-first state is kept in the box's entry: taken with
            // it, never apart, and never found.
            let rank_first = |rows: usize| {
                let mut e = IncrementalEnvelope::<3>::new_rank_first(vec![1, 2, 3]);
                e.rows = rows;
                e.orders = [s1, s2].map(|s| (s, plain(s))).into();
                let boxed = e.mark();
                kept::RankFirst { state: e, boxed }
            };
            kept::store(fam(204), vec![s1, s2], vec![(1, 0), (1, 0)], true, mk(30), Some(rank_first(40)), cap);
            kept::store(fam(205), vec![s1, s2], vec![(1, 0), (1, 0)], false, mk(50), Some(rank_first(60)), cap);
            let found = kept::find::<3>(&fam(205), &[s1, s2], &vec![(1, 0), (1, 0)], &orders).expect("the box alone");
            assert_eq!((found.rows, found.rank_first), (50, false));
            let (state, _, _, beside) = kept::take::<3>(&fam(204), &[s1, s2], &vec![(1, 0), (1, 0)], &orders, any).expect("the box");
            assert_eq!((state.rows, state.rank_first), (30, false));
            assert_eq!(beside.map(|b| (b.state.rows, b.state.rank_first)), Some((40, true)));
            assert!(kept::take::<3>(&fam(204), &[s1, s2], &vec![(3, 0), (1, 0)], &orders, any).is_none());
            // At most `RAISED_DOTS` more dots, and never a higher rank bound.
            kept::store(fam(206), vec![s1], vec![(3, 0)], true, mk(60), None, cap);
            kept::store(fam(206), vec![s2], vec![(1, 1)], true, mk(70), None, cap);
            assert!(kept::take::<3>(&fam(206), &[s1, s2], &vec![(0, 0), (1, 0)], &orders, any).is_none());
            assert_eq!(kept::take::<3>(&fam(206), &[s1, s2], &vec![(1, 0), (1, 1)], &orders, any).map(|t| t.0.rows), Some(70));
            assert_eq!(kept::take::<3>(&fam(206), &[s1, s2], &vec![(1, 0), (0, 1)], &orders, any).map(|t| t.0.rows), Some(60));
            assert!(kept::takes((3, 0), (1, 0)) && !kept::takes((4, 0), (1, 0)));
            assert!(kept::takes((1, 0), (2, 1)) && !kept::takes((3, 0), (2, 1)) && !kept::takes((1, 1), (2, 0)));
            // Review E3 L4: the call's `admit` (run outside the store's lock)
            // sees the boxes largest first; one it refuses stays kept, and the
            // next is taken.
            kept::store(fam(207), vec![s1, s2], vec![(1, 0), (1, 0)], true, mk(90), None, cap);
            kept::store(fam(207), vec![s1, s2], vec![(0, 0), (1, 0)], true, mk(80), None, cap);
            let seen = Mutex::new(Vec::new());
            let refuse_larger = |_: &[[bool; 3]], b: &Budgets, _: usize, _: usize| {
                seen.lock().unwrap().push(b.clone());
                b[0] != (1, 0)
            };
            let taken = kept::take::<3>(&fam(207), &[s1, s2], &vec![(1, 0), (1, 0)], &orders, refuse_larger);
            assert_eq!(taken.map(|t| t.0.rows), Some(80));
            assert_eq!(*seen.lock().unwrap(), vec![vec![(1, 0), (1, 0)], vec![(0, 0), (1, 0)]]);
            assert_eq!(kept::take::<3>(&fam(207), &[s1, s2], &vec![(1, 0), (1, 0)], &orders, any).map(|t| t.0.rows), Some(90));
            // E10 (D0434): `admit` sees each box's rows and pivots; one
            // `oversized` for the call's own box of 100 equations (here at any
            // pivots) is declined and stays kept, and the smaller is taken.
            kept::store(fam(208), vec![s1, s2], vec![(1, 0), (1, 0)], true, mk(400), None, cap);
            kept::store(fam(208), vec![s1, s2], vec![(0, 0), (1, 0)], true, mk(150), None, cap);
            let sizes = Mutex::new(Vec::new());
            let decline = |_: &[[bool; 3]], _: &Budgets, rows: usize, pivots: usize| {
                sizes.lock().unwrap().push((rows, pivots));
                !kept::oversized(rows, pivots, 100, 0)
            };
            let taken = kept::take::<3>(&fam(208), &[s1, s2], &vec![(1, 0), (1, 0)], &orders, decline);
            assert_eq!(taken.map(|t| t.0.rows), Some(150));
            assert_eq!(*sizes.lock().unwrap(), vec![(400, 0), (150, 0)]);
            assert_eq!(kept::take::<3>(&fam(208), &[s1, s2], &vec![(1, 0), (1, 0)], &orders, any).map(|t| t.0.rows), Some(400));
        });
    }

    /// E10 (D0434): a kept box is [`kept::oversized`] for a call's own box at
    /// [`kept::OVERSIZED`] times its equations or more, and only with the
    /// pivots of a box whose targets the F_p reconstruction may take
    /// ([`reconstruct::kept_box_pivots`]: none with it `off`).
    #[test]
    fn an_oversized_kept_box_is_one_the_reconstruction_would_pass_over() {
        let priced = reconstruct::MIN_STRUCTURAL;
        assert!(kept::oversized(200, priced, 100, priced));
        assert!(!kept::oversized(199, priced, 100, priced));
        assert!(!kept::oversized(10_000, priced - 1, 100, priced));
        // D0434's family round 1 (e9-merged): round 0's box of 1,249,275 rows
        // and 964,639 pivots against its own of 458,120 equations.
        assert!(kept::oversized(1_249_275, 964_639, 458_120, priced));
        assert!(!kept::oversized(1_249_275, 964_639, 458_120, usize::MAX));
        assert!(!kept::oversized(1_249_275, 964_639, 700_000, priced));
        for (mode, pivots) in [
            (reconstruct::Mode::Auto, priced),
            (reconstruct::Mode::Force, priced),
            (reconstruct::Mode::Off, usize::MAX),
        ] {
            reconstruct::TEST_MODE.set(Some(mode));
            assert_eq!(reconstruct::kept_box_pivots(), pivots);
        }
        reconstruct::TEST_MODE.set(None);
    }

    /// Review E1 (E3): five alternating `per_sector` + `masters` calls on
    /// one family, with smaller and larger dotted targets. A smaller call
    /// may take the larger call's kept box (the same rank bound, at most
    /// `kept::RAISED_DOTS` more dots), but bounds never creep: no box offered
    /// for keeping after the larger call holds more dots than the larger
    /// call's own, every held rank bound stays 0, and the masters checks'
    /// rank-first states are offered beside their boxes. Whether a box was taken depends on
    /// the process-wide store, which other tests shed; `tests/native_envelope.rs`
    /// checks the extensions themselves.
    #[test]
    fn alternating_master_checks_never_creep_the_kept_bounds() {
        use crate::reduction::ReductionBackend as _;
        use crate::Integral;
        let gram = vec![vec![Atom::num(7)]];
        let mut family = level_sunrise();
        family.propagators[2] = crate::Propagator::quadratic(&[1, 1], &[-1], Atom::num(19), &gram).unwrap();
        family.name = "envelope_creep_sunrise".into();
        let small = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 2, 0, 0])];
        let large = [Integral(vec![3, 2, 1, 0, 0]), Integral(vec![2, 2, 2, 0, 0])];
        let backend = crate::RustRedBackend {
            envelope: Some(EnvelopeOptions {
                dots: 0,
                rank: 0,
                masters: true,
                per_sector: true,
                ..Default::default()
            }),
            ..Default::default()
        };
        let epsilon = Rational::from((1, 10));
        kept::STORED.with_borrow_mut(Vec::clear);
        let (mut held, mut rank_first) = (Vec::new(), 0);
        for (call, targets) in [&small[..], &large, &small, &large, &small].into_iter().enumerate() {
            backend.reduce_at_epsilon(&family, targets, &epsilon, &crate::RunContext::default()).unwrap();
            let stored = kept::STORED.with_borrow_mut(std::mem::take);
            assert!(stored.iter().all(|s| s.held_rank == 0), "call {call}: {stored:?}");
            rank_first += stored.iter().filter(|s| s.rank_first).count();
            held.push(stored.iter().filter(|s| !s.rank_first).map(|s| s.held_dots).max().expect("a kept box"));
        }
        let larger = held[1];
        assert!(held[0] <= larger, "{held:?}");
        assert!(held[2..].iter().all(|&dots| dots <= larger), "the kept bounds crept: {held:?}");
        assert!(rank_first > 0, "no rank-first state was offered for keeping");
    }

    /// Review W B1: an extension in other orders declines (`extend` checks
    /// this first); sectors only one side orders never conflict.
    #[test]
    fn an_extension_in_other_orders_conflicts() {
        let s1 = [true, false, false];
        let s2 = [true, true, false];
        let plain = |s: [bool; 3]| IntegralOrder::new(s, [false; 3]);
        let own: HashMap<[bool; 3], IntegralOrder<3>> = [s1, s2].map(|s| (s, plain(s))).into();
        let mut call = own.clone();
        call.insert([false, true, true], plain([false, true, true]));
        assert_eq!(order_conflict(&own, &call), None);
        call.insert(s2, plain(s2).with_permutation([1, 0, 2]).unwrap());
        assert_eq!(order_conflict(&own, &call), Some(s2));
    }

    /// Whether the bubble permutation changes the sector orders the kept-box
    /// key ignores: count integral pairs whose comparison differs.
    #[test]
    fn review_w_bubble_permutation_changes_the_order() {
        use crate::{IntegralFamily, Propagator};
        let gram = vec![vec![Atom::num(7)]];
        let line = |loops: &[i64], external: &[i64], mass: i64| {
            Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
        };
        let eps = symbol!("review_w::eps");
        let family = IntegralFamily {
            name: "review_w_sunrise".into(),
            loops: vec!["k1".into(), "k2".into()],
            external: vec!["p".into()],
            external_gram: gram.clone(),
            propagators: vec![
                line(&[1, 0], &[0], 0),
                line(&[1, 1], &[0], 0),
                line(&[0, 1], &[0], 1),
                line(&[0, 1], &[-1], 1),
                line(&[1, 0], &[-1], 0),
            ],
            physical_propagators: 4,
            epsilon: eps,
            dimension: 4,
        };
        let dimension = Atom::num(4) - Atom::num(2) * Atom::var(eps);
        let mut differing_sectors = 0;
        let mut differing_pairs = 0usize;
        for bits in 1u32..16 {
            let sector: [bool; 5] = std::array::from_fn(|a| a < 4 && bits & (1 << a) != 0);
            let Some(pattern) = crate::bubble::Bubble::find(&family, &sector, dimension.clone()).unwrap() else { continue };
            let plain = IntegralOrder::new(sector, [false; 5]);
            let permuted = plain.clone().with_permutation(pattern.permutation().try_into().unwrap()).unwrap();
            let mut ints: Vec<[i16; 5]> = Vec::new();
            for a in 0..3i16 { for b in 0..3i16 { for c in 0..3i16 { for r in 0..3i16 {
                let mut p = [0i16; 5];
                let extra = [a, b, c, (a + b) % 3];
                for k in 0..4 { p[k] = if sector[k] { 1 + extra[k] } else { -((extra[k] + r) % 2) }; }
                p[4] = -r;
                ints.push(p);
            }}}}
            ints.sort_unstable(); ints.dedup();
            let num: Vec<_> = ints.iter().map(|p| NativeIntegral::numeric(*p).unwrap()).collect();
            let mut d = 0;
            for i in 0..num.len() { for j in 0..num.len() {
                if plain.compare(&num[i], &num[j]) != permuted.compare(&num[i], &num[j]) { d += 1; }
            }}
            eprintln!("REVIEWW sector {sector:?}: permutation {:?}, {d} of {} pairs order differently", pattern.permutation(), num.len() * num.len());
            if d > 0 { differing_sectors += 1; differing_pairs += d; }
        }
        eprintln!("REVIEWW {differing_sectors} sectors, {differing_pairs} pairs differ");
    }

    /// The paper two-loop family's bubble sector: the tie permutation that
    /// `bubble_subloops` adds changes the order of integrals the kept-box key
    /// treats as one family.
    #[test]
    fn review_w_paper_bubble_permutation_changes_the_order() {
        let (family, _) = crate::benchmarks::paper_two_loop().unwrap();
        let (family, _) = family.deform(symbol!("review_w_paper_eta"), &crate::MassMode::Auto).unwrap();
        let sector = [false, false, true, true, true, true, true, false, false];
        let pattern = crate::bubble::Bubble::find(&family, &sector, Atom::num(4) - Atom::num(2) * Atom::var(family.epsilon))
            .unwrap()
            .unwrap();
        let plain = IntegralOrder::new(sector, [false; 9]);
        let permuted = plain.clone().with_permutation(pattern.permutation().try_into().unwrap()).unwrap();
        let mut ints = Vec::new();
        for a in 1..=3i16 { for b in 1..=3i16 { for c in 1..=2i16 { for rank in 0..=2i16 { for r2 in 0..=1i16 {
            ints.push(NativeIntegral::numeric([0, 0, a, c, 1, 1, b, -rank, -r2]).unwrap());
        }}}}}
        let mut differ = 0;
        let mut example = None;
        for x in &ints { for y in &ints {
            if plain.compare(x, y) != permuted.compare(x, y) {
                differ += 1;
                example.get_or_insert((x.clone(), y.clone(), plain.compare(x, y), permuted.compare(x, y)));
            }
        }}
        eprintln!("REVIEWW paper bubble: permutation {:?}; {differ} of {} ordered pairs differ; e.g. {example:?}", pattern.permutation(), ints.len() * ints.len());
        assert!(differ > 0);
    }

    // -----------------------------------------------------------------------
    // The parallel sector search against RustRed's own.

    fn no_govern(_: usize) -> Result<Option<crate::governor::Reservation>> {
        Ok(None)
    }

    /// `cases` in RustRed's order: decreasing indices, no repeats.
    fn rustred_order<const N: usize>(cases: &[[i16; N]]) -> Vec<[i16; N]> {
        let mut ordered = cases.to_vec();
        ordered.sort_unstable();
        ordered.dedup();
        ordered.reverse();
        ordered
    }

    /// `reduce_sector` on `cases` (in RustRed's order) at `depth` on four
    /// threads, stepped by depth or (`unstepped`) taking every seed at once,
    /// with no rule in the level loop.
    fn sector_search<const N: usize>(
        sources: &SourceSystem<N>,
        order: &IntegralOrder<N>,
        cases: &[[i16; N]],
        depth: u32,
        zero: &[[bool; N]],
        unstepped: bool,
    ) -> SectorSearch<N> {
        sector_search_ruled(sources, order, cases, depth, zero, unstepped, &|_| false)
    }

    /// [`sector_search`] with the level loop's rules at the integrals
    /// `has_rule` names.
    fn sector_search_ruled<const N: usize>(
        sources: &SourceSystem<N>,
        order: &IntegralOrder<N>,
        cases: &[[i16; N]],
        depth: u32,
        zero: &[[bool; N]],
        unstepped: bool,
        has_rule: &dyn Fn(&[i16; N]) -> bool,
    ) -> SectorSearch<N> {
        let frozen: [bool; N] = std::array::from_fn(|a| a >= sources.active_arity());
        let seeds = sector_seeds(cases, depth, frozen);
        let pool = pool4();
        let threads = |n: usize, f: &(dyn Fn(usize) + Sync)| {
            use rayon::prelude::*;
            pool.install(|| (0..n).into_par_iter().for_each(f));
        };
        let runtime = Runtime {
            check: &|| Ok(()),
            parallel: &threads,
            workers: 4,
            govern: &no_govern,
            kept_bytes: 0,
            memory_budget: 0,
        };
        UNSTEPPED.with(|u| u.set(unstepped));
        let found = reduce_sector(sources, order, cases, seeds, depth, frozen, zero, has_rule, &runtime, &|_| Ok(()));
        UNSTEPPED.with(|u| u.set(false));
        found.unwrap().unwrap_or_else(|reason| panic!("declined: {reason}"))
    }

    #[test]
    fn parallel_sector_search_reconstructs_direct_rules_over_fp_and_respects_ruled_tail_pivots() {
        let epsilon = Rational::from((1, 4129));
        let family = level_sunrise().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<5>::from_family_with_lorentz(&family, false).unwrap();
        let top = [true, true, true, false, false];
        let zero = vec![[false; 5], [true, false, false, false, false]];
        let solver = sector_solver(&sources, top, None, &zero);
        let cases = rustred_order(&[[3, 1, 1, 0, 0], [2, 2, 1, 0, 0], [1, 1, 1, -2, 0], [2, 1, 1, -1, -1]]);

        let expand_batch = |batch: &RawBatch<5>, start: [i16; 5]| -> BTreeMap<[i16; 5], Coefficient> {
            let map: HashMap<[i16; 5], &Vec<([i16; 5], Coefficient)>> =
                batch.rules.iter().map(|r| (r.target, &r.rhs)).collect();
            let mut work: BTreeMap<[i16; 5], Coefficient> = BTreeMap::new();
            let mut leaves: BTreeMap<[i16; 5], Coefficient> = BTreeMap::new();
            let sample = &batch.rules[0].rhs[0].1;
            let one = <Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
                sample.numerator.one(),
                sample.denominator.one(),
                &Z,
                false,
            );
            work.insert(start, one);
            while let Some((node, coeff)) = work.pop_last() {
                if coeff.is_zero() {
                    continue;
                }
                if let Some(rhs) = map.get(&node) {
                    for (child, c) in *rhs {
                        let prod = &coeff * c;
                        work.entry(*child)
                            .and_modify(|e| *e = &*e + &prod)
                            .or_insert(prod);
                    }
                } else {
                    leaves
                        .entry(node)
                        .and_modify(|e| *e = &*e + &coeff)
                        .or_insert(coeff);
                }
            }
            leaves.retain(|_, c| !c.is_zero());
            leaves
        };

        // First: no pre-existing level-loop rules.
        reconstruct::TEST_MODE.set(Some(reconstruct::Mode::Off));
        let exact = sector_search_ruled(&sources, solver.ordering(), &cases, 2, &zero, false, &|_| false);
        reconstruct::TEST_MODE.set(Some(reconstruct::Mode::Force));
        let fp = sector_search_ruled(&sources, solver.ordering(), &cases, 2, &zero, false, &|_| false);
        reconstruct::TEST_MODE.set(None);

        assert!(fp.summary.contains("by F_p reconstruction"), "{}", fp.summary);
        assert_eq!(fp.batch.residuals, exact.batch.residuals);
        assert_sector_rules(&fp, solver.ordering(), top, &zero);
        let reached: Vec<[i16; 5]> = cases.iter().copied().filter(|c| !exact.batch.residuals.contains(c)).collect();
        assert!(!reached.is_empty());
        assert_eq!(fp.batch.rules.len(), reached.len());
        for &c in &reached {
            assert_eq!(expand_batch(&fp.batch, c), expand_batch(&exact.batch, c), "mismatch for {c:?}");
        }

        // Second: mark one non-target tail pivot as already ruled in the level loop;
        // both exact and F_p must stop at that ruled tail pivot and agree identically.
        let case_set: HashSet<[i16; 5]> = cases.iter().copied().collect();
        let tail_pivot = exact
            .batch
            .rules
            .iter()
            .map(|r| r.target)
            .find(|t| !case_set.contains(t))
            .expect("expected at least one tail pivot in sunrise sector search");
        let is_ruled = |p: &[i16; 5]| *p == tail_pivot;
        reconstruct::TEST_MODE.set(Some(reconstruct::Mode::Off));
        let exact_ruled = sector_search_ruled(&sources, solver.ordering(), &cases, 2, &zero, false, &is_ruled);
        reconstruct::TEST_MODE.set(Some(reconstruct::Mode::Force));
        let fp_ruled = sector_search_ruled(&sources, solver.ordering(), &cases, 2, &zero, false, &is_ruled);
        reconstruct::TEST_MODE.set(None);

        assert!(fp_ruled.summary.contains("by F_p reconstruction"), "{}", fp_ruled.summary);
        assert_eq!(fp_ruled.ruled, exact_ruled.ruled);
        assert!(fp_ruled.ruled >= 1);
        assert!(!fp_ruled.batch.rules.iter().any(|r| r.target == tail_pivot));
        assert_sector_rules(&fp_ruled, solver.ordering(), top, &zero);
        for &c in &reached {
            assert_eq!(
                expand_batch(&fp_ruled.batch, c),
                expand_batch(&exact_ruled.batch, c),
                "ruled-tail mismatch for {c:?}"
            );
        }
    }

    /// The sector solver of `sector` with a `permutation` and `zero` sectors.
    fn sector_solver<'a, const N: usize>(
        sources: &'a SourceSystem<N>,
        sector: [bool; N],
        permutation: Option<[usize; N]>,
        zero: &[[bool; N]],
    ) -> rustred::solver::SectorSolver<'a, N> {
        let config = rustred::solver::SectorConfig {
            zero_sectors: Arc::from(zero.to_vec()),
            permutation,
            ..Default::default()
        };
        rustred::solver::SectorSolver::new(sources, sector, config).unwrap()
    }

    /// Every rule of a sector search descends strictly in `order` and lies
    /// in `sector`'s subsectors outside the `zero` sectors.
    fn assert_sector_rules<const N: usize>(found: &SectorSearch<N>, order: &IntegralOrder<N>, sector: [bool; N], zero: &[[bool; N]]) {
        let zero: HashSet<[bool; N]> = zero.iter().copied().collect();
        for rule in &found.batch.rules {
            let target = NativeIntegral::numeric(rule.target).unwrap();
            for (term, coefficient) in &rule.rhs {
                assert!(!coefficient.is_zero());
                let s = term.map(|n| n > 0);
                assert!((0..N).all(|a| !s[a] || sector[a]) && !zero.contains(&s), "{term:?}");
                let term = NativeIntegral::numeric(*term).unwrap();
                assert_eq!(order.compare(&target, &term), Ordering::Less);
            }
        }
    }

    /// `reduce_sector` against `SectorSolver::solve_numeric_cases` on the
    /// same cases, depth, order and zero sectors, searching them together and
    /// each case alone: every case RustRed solves alone is reached, every
    /// residual is a residual of RustRed's search of that case alone (whose
    /// whole ball the search took), every rule descends in the order and lies
    /// in the sector's subsectors outside the zero sectors, and with no rule
    /// from RustRed's search of all the cases the outcome is RustRed's (the
    /// same residuals in the same order, the same seeds, every seed taken).
    /// Stepped by depth, its residuals hold those of the search that takes
    /// every seed at once (in order), and it takes no more seeds. Returns
    /// (RustRed's rules, ours).
    fn sector_against_rustred<const N: usize>(
        sources: &SourceSystem<N>,
        sector: [bool; N],
        permutation: Option<[usize; N]>,
        cases: &[[i16; N]],
        depth: u32,
        zero: &[[bool; N]],
    ) -> (usize, usize) {
        use rustred::solver::{CoordinateCase, SearchOptions};
        let solver = sector_solver(sources, sector, permutation, zero);
        let coordinates = |cases: &[[i16; N]]| -> Vec<CoordinateCase<N>> {
            cases.iter().map(|c| CoordinateCase::new(c.map(Some)).unwrap()).collect()
        };
        let search = |cases: &[[i16; N]]| {
            solver
                .solve_numeric_cases(coordinates(cases), SearchOptions { max_depth: Some(depth), ..Default::default() })
                .unwrap()
        };
        let reference = search(cases);
        let powers = |i: &NativeIntegral<N>| -> [i16; N] { std::array::from_fn(|a| i.powers()[a].value()) };
        let ordered = rustred_order(cases);
        let found = sector_search(sources, solver.ordering(), &ordered, depth, zero, false);
        let whole = sector_search(sources, solver.ordering(), &ordered, depth, zero, true);
        assert_eq!((whole.taken_seeds, whole.depth, whole.steps), (whole.seeds, None, 1));
        // The one-step search's residuals, in order, among the stepped one's.
        let mut residuals = found.batch.residuals.iter();
        for case in &whole.batch.residuals {
            assert!(residuals.any(|r| r == case), "{case:?}: {}\n{}", found.summary, whole.summary);
        }
        assert!(found.taken_seeds <= found.seeds && found.taken_rows <= found.rows, "{}", found.summary);
        assert_eq!(found.taken.len(), found.taken_seeds);
        let frozen: [bool; N] = std::array::from_fn(|a| a >= sources.active_arity());
        match found.depth {
            Some(radius) => assert!(found.batch.residuals.is_empty() && radius <= depth, "{}", found.summary),
            None => {
                for case in &found.batch.residuals {
                    let ball = sector_seeds(&[*case], depth, frozen);
                    assert!(ball.iter().all(|s| found.taken.contains(s)), "{case:?}'s ball: {}", found.summary);
                }
            }
        }
        assert_sector_rules(&whole, solver.ordering(), sector, zero);
        let solved: BTreeSet<[i16; N]> = reference.rules.iter().map(|r| powers(&r.target)).collect();
        // The cases' rules first, then those of pivots in their tails: in
        // the sector, once each, each in the tail of another rule.
        let reached: BTreeSet<[i16; N]> =
            found.batch.rules.iter().map(|r| r.target).filter(|t| ordered.contains(t)).collect();
        let (own, tails) = found.batch.rules.split_at(reached.len());
        assert!(own.iter().all(|r| reached.contains(&r.target)), "{}", found.summary);
        let targets: BTreeSet<[i16; N]> = found.batch.rules.iter().map(|r| r.target).collect();
        assert_eq!(targets.len(), found.batch.rules.len(), "{}", found.summary);
        for rule in tails {
            assert!(!ordered.contains(&rule.target) && rule.target.map(|n| n > 0) == sector, "{:?}", rule.target);
            assert!(
                found.batch.rules.iter().any(|r| r.target != rule.target && r.rhs.iter().any(|(t, _)| *t == rule.target)),
                "{:?}",
                rule.target
            );
        }
        // Each case searched alone by RustRed: solved there, it is reached;
        // a residual here is a residual there.
        for case in &ordered {
            let alone = search(&[*case]);
            let solved_alone = alone.rules.iter().any(|r| powers(&r.target) == *case);
            assert_eq!(solved_alone, !alone.residuals.iter().any(|c| powers(&c.integral()) == *case), "{case:?}");
            if solved_alone {
                assert!(reached.contains(case), "RustRed solves {case:?} alone; not reached: {}", found.summary);
            }
            if found.batch.residuals.contains(case) {
                assert!(!solved_alone, "{case:?} is no residual of RustRed's search of it alone");
            }
        }
        assert_eq!(found.batch.residuals.len() + reached.len(), ordered.len());
        if reference.rules.is_empty() {
            let residuals: Vec<[i16; N]> = reference.residuals.iter().map(|c| powers(&c.integral())).collect();
            assert_eq!(found.batch.residuals, residuals);
            assert_eq!(found.seeds, reference.stats.seeds);
            assert_eq!((found.taken_seeds, found.exact_trace_rows), (found.seeds, 0));
        }
        assert_sector_rules(&found, solver.ordering(), sector, zero);
        (solved.len(), reached.len())
    }

    fn level_sunrise() -> crate::IntegralFamily {
        let gram = vec![vec![Atom::num(7)]];
        let line = |loops: &[i64], external: &[i64], mass: i64| {
            crate::Propagator::quadratic(loops, external, Atom::num(mass), &gram).unwrap()
        };
        crate::IntegralFamily {
            name: "envelope_sector_sunrise".into(),
            loops: vec!["k1".into(), "k2".into()],
            external: vec!["p".into()],
            external_gram: gram.clone(),
            propagators: vec![
                line(&[1, 0], &[0], 1),
                line(&[0, 1], &[0], 2),
                line(&[1, 1], &[-1], 3),
                line(&[1, 0], &[1], 0),
                line(&[0, 1], &[1], 0),
            ],
            physical_propagators: 3,
            epsilon: symbol!("envelope_sector::eps"),
            dimension: 4,
        }
    }

    /// The equal-mass five-loop vacuum banana (as `tests/native_envelope.rs`).
    fn level_banana() -> crate::IntegralFamily {
        let mut propagators = Vec::new();
        for i in 0..5 {
            let mut loops = [0i64; 5];
            loops[i] = 1;
            propagators.push(crate::Propagator::quadratic(&loops, &[], Atom::num(-1), &[]).unwrap());
        }
        propagators.push(crate::Propagator::quadratic(&[1, 1, 1, 1, 1], &[], Atom::num(-1), &[]).unwrap());
        for (i, j) in (0..5).flat_map(|i| (i + 1..5).map(move |j| (i, j))) {
            if (i, j) == (3, 4) {
                continue;
            }
            let mut loops = [0i64; 5];
            loops[i] = 1;
            loops[j] = 1;
            propagators.push(crate::Propagator::quadratic(&loops, &[], Atom::new(), &[]).unwrap());
        }
        crate::IntegralFamily {
            name: "envelope_sector_banana".into(),
            loops: (1..=5).map(|i| format!("k{i}")).collect(),
            external: vec![],
            external_gram: vec![],
            propagators,
            physical_propagators: 6,
            epsilon: symbol!("envelope_sector::banana_eps"),
            dimension: 2,
        }
    }

    #[test]
    fn a_parallel_sector_search_reaches_what_rustred_solves_and_is_rustred_without_rules() {
        let epsilon = Rational::from((1, 2700));
        let (mut with_rules, mut without) = (0, 0);
        let mut tally = |(solved, reached): (usize, usize)| {
            if solved == 0 && reached == 0 {
                without += 1;
            } else {
                with_rules += 1;
            }
        };
        // Two loops, three masses: the top sector and a two-line sector, with
        // and without the zero (lineless) sector, at depths 1 to 3.
        let family = level_sunrise().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<5>::from_family_with_lorentz(&family, false).unwrap();
        let top = [true, true, true, false, false];
        let two = [true, false, true, false, false];
        for depth in 1..=3 {
            for zero in [vec![], vec![[false; 5]]] {
                tally(sector_against_rustred(&sources, top, None, &[[1, 1, 1, 0, 0]], depth, &zero));
                tally(sector_against_rustred(
                    &sources,
                    top,
                    None,
                    &[[2, 2, 1, 0, 0], [1, 1, 1, -2, 0], [2, 1, 1, -1, -1], [1, 1, 1, 0, 0], [3, 1, 1, 0, 0]],
                    depth,
                    &zero,
                ));
                tally(sector_against_rustred(&sources, two, None, &[[2, 0, 1, 0, 0], [1, 0, 1, -1, 0]], depth, &zero));
            }
        }
        // The paper two-loop family with an auxiliary mass, whose bubble
        // sector has a tie permutation: plain and permuted orders, and zero
        // subsectors (every sector of at most one line, a quotient both
        // searches take alike).
        let (paper, _) = crate::benchmarks::paper_two_loop().unwrap();
        let (paper, _) = paper.deform(symbol!("envelope_sector::eta"), &crate::MassMode::Propagators(vec![4])).unwrap();
        let sector = [false, false, true, true, true, true, true, false, false];
        let pattern = crate::bubble::Bubble::find(&paper, &sector, Atom::num(4) - Atom::num(2) * Atom::var(paper.epsilon))
            .unwrap();
        let converted = paper.convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<9>::from_family_with_lorentz(&converted, false).unwrap();
        let mut small = Vec::new();
        for bits in 0u32..(1 << 9) {
            if bits.count_ones() <= 1 {
                small.push(std::array::from_fn(|a| bits & (1 << a) != 0));
            }
        }
        let permutation: Option<[usize; 9]> = pattern.as_ref().map(|p| p.permutation().try_into().unwrap());
        let corner = sector.map(i16::from);
        let dotted = [0, 0, 2, 1, 1, 1, 1, 0, 0];
        let numerator = [0, 0, 1, 1, 1, 1, 1, -1, 0];
        for permutation in [None, permutation] {
            for zero in [vec![], small.clone()] {
                for depth in 1..=2 {
                    tally(sector_against_rustred(&sources, sector, permutation, &[corner, dotted, numerator], depth, &zero));
                }
            }
        }
        // Five loops: the banana's top sector and a five-line subsector.
        let family = level_banana().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<15>::from_family_with_lorentz(&family, false).unwrap();
        let mut top = [false; 15];
        top[..6].iter_mut().for_each(|a| *a = true);
        let mut five = top;
        five[5] = false;
        let mut dotted = top.map(i16::from);
        dotted[0] = 2;
        let mut numerator = top.map(i16::from);
        numerator[6] = -1;
        for depth in 1..=2 {
            tally(sector_against_rustred(&sources, top, None, &[top.map(i16::from), dotted, numerator], depth, &[]));
            tally(sector_against_rustred(&sources, five, None, &[five.map(i16::from)], depth, &[[false; 15]]));
        }
        eprintln!("parallel sector search: {with_rules} searches with rules, {without} without");
        assert!(with_rules > 0 && without > 0);
    }

    /// A stepped sector search stops at the radius where every case is
    /// reached, having taken only the balls of that radius, far fewer seeds
    /// than the union of radius `max_depth`. Its rules descend in the
    /// sector's order, and it reaches exactly the cases of the one-step
    /// search (none left as residuals by either): the sunrise's
    /// `[1, 1, 1, 0, -1]` at depth 3 (7 of 71 seeds) and the five-loop
    /// banana's `[1, 1, 1, 1, 1, 2, 0, ...]` at depth 2 (17 of 151), both at
    /// radius 1. A case reached at radius 0 drops out of the next radius:
    /// `[2, 1, 1, -1, -1]` is reached by the rows at itself and at
    /// `[1, 1, 1, 0, -1]`, so only the second case's radius-1 ball is taken
    /// (8 of 51 seeds). No set of these families' small cases is reached
    /// whole at radius 0 (a case's own rows hold harder integrals; no pair or
    /// triple of 21 sunrise cases, no pair of 36 banana cases).
    #[test]
    fn a_stepped_sector_search_stops_at_the_radius_that_reaches_every_case() {
        let epsilon = Rational::from((1, 2700));
        fn stops_at<const N: usize>(sources: &SourceSystem<N>, sector: [bool; N], cases: &[[i16; N]], depth: u32, radius: u32) {
            let solver = sector_solver(sources, sector, None, &[]);
            let ordered = rustred_order(cases);
            let found = sector_search(sources, solver.ordering(), &ordered, depth, &[], false);
            let whole = sector_search(sources, solver.ordering(), &ordered, depth, &[], true);
            assert_eq!(found.depth, Some(radius), "{}", found.summary);
            assert!(found.batch.residuals.is_empty() && whole.batch.residuals.is_empty(), "{}\n{}", found.summary, whole.summary);
            let frozen: [bool; N] = std::array::from_fn(|a| a >= sources.active_arity());
            let ball = sector_seeds(&ordered, radius, frozen).len();
            assert!(found.taken_seeds <= ball && 2 * found.taken_seeds < found.seeds, "{} (ball {ball})", found.summary);
            assert_eq!(found.taken_rows, found.taken_seeds * templates(sources).len());
            assert_eq!((found.seeds, found.rows), (whole.seeds, whole.rows));
            assert!(found.summary.contains(&format!("every case reached at radius {radius} of {depth}")), "{}", found.summary);
            // The same cases' rules (the pivots of their tails depend on the
            // rows taken).
            let targets = |s: &SectorSearch<N>| {
                s.batch.rules.iter().map(|r| r.target).filter(|t| ordered.contains(t)).collect::<Vec<_>>()
            };
            assert_eq!(targets(&found), ordered);
            assert_eq!(targets(&whole), ordered);
            assert_sector_rules(&found, solver.ordering(), sector, &[]);
        }
        let family = level_sunrise().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<5>::from_family_with_lorentz(&family, false).unwrap();
        let top = [true, true, true, false, false];
        let pair = rustred_order(&[[2, 1, 1, -1, -1], [1, 1, 1, 0, -1]]);
        stops_at(&sources, top, &pair, 2, 1);
        let solver = sector_solver(&sources, top, None, &[]);
        let found = sector_search(&sources, solver.ordering(), &pair, 2, &[], false);
        let frozen: [bool; 5] = std::array::from_fn(|a| a >= sources.active_arity());
        let second = sector_seeds(&[[1, 1, 1, 0, -1]], 1, frozen);
        assert_eq!(found.taken_seeds, second.len() + 1, "{}", found.summary);
        assert!(found.taken_seeds < sector_seeds(&pair, 1, frozen).len(), "{}", found.summary);
        stops_at(&sources, top, &[[1, 1, 1, 0, -1]], 3, 1);
        stops_at(&sources, top, &[[2, 1, 1, -1, 0], [1, 1, 1, -1, 0]], 2, 1);
        let family = level_banana().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<15>::from_family_with_lorentz(&family, false).unwrap();
        let mut top = [false; 15];
        top[..6].iter_mut().for_each(|a| *a = true);
        let mut dotted = top.map(i16::from);
        dotted[5] = 2;
        stops_at(&sources, top, &[dotted], 2, 1);
    }

    /// A case still unreached at `max_depth` is a residual once its own ball
    /// of radius `max_depth` is taken whole, and the search stops there: the
    /// master `[1, 1, 1, 0, 0]` beside a case reached at radius 1 (the
    /// search goes on past that case, but takes no more of its balls than
    /// the master's hold: fewer seeds than the union), and the banana's
    /// master corner alone (whose ball is the union). The residuals are
    /// RustRed's, in RustRed's order, and the summary says so.
    #[test]
    fn a_stepped_sector_search_leaves_a_residual_once_its_own_ball_is_taken() {
        let epsilon = Rational::from((1, 2700));
        let family = level_sunrise().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<5>::from_family_with_lorentz(&family, false).unwrap();
        let top = [true, true, true, false, false];
        let frozen: [bool; 5] = std::array::from_fn(|a| a >= sources.active_arity());
        let solver = sector_solver(&sources, top, None, &[]);
        let ordered = rustred_order(&[[1, 1, 1, 0, 0], [1, 1, 1, 0, -1]]);
        let found = sector_search(&sources, solver.ordering(), &ordered, 3, &[], false);
        assert_eq!(found.depth, None, "{}", found.summary);
        let ball = sector_seeds(&[[1, 1, 1, 0, 0]], 3, frozen);
        assert!(ball.iter().all(|s| found.taken.contains(s)), "{}", found.summary);
        assert!(found.taken_seeds < found.seeds && found.taken_rows < found.rows, "{}", found.summary);
        assert_eq!(found.batch.residuals, vec![[1, 1, 1, 0, 0]], "{}", found.summary);
        assert_eq!(found.batch.rules[0].target, [1, 1, 1, 0, -1], "{}", found.summary);
        assert!(found.batch.rules.iter().all(|r| r.target != [1, 1, 1, 0, 0]), "{}", found.summary);
        let note = format!(
            "{} seeds and {} rows taken in {} steps, 1 cases unreached with their own balls of radius 3 taken, ",
            found.taken_seeds, found.taken_rows, found.steps
        );
        assert!(found.summary.contains(&note), "{}", found.summary);
        // The master's ball overlaps the other case's, which was reached
        // before its ball was taken whole: reported (Review E4 L6).
        assert_eq!(found.overlapping, Some(1), "{}", found.summary);
        assert!(
            found.summary.contains(", 1 of the 1 unreached cases' balls overlap the ball of a case not taken whole (the union might reach them)"),
            "{}",
            found.summary
        );
        // Above the cap the overlaps are not counted (Review E5 L4), and the
        // search is otherwise the same.
        TEST_OVERLAP_CASES.set(Some(1));
        let capped = sector_search(&sources, solver.ordering(), &ordered, 3, &[], false);
        TEST_OVERLAP_CASES.set(None);
        assert_eq!(capped.overlapping, None, "{}", capped.summary);
        assert!(
            capped.summary.contains(", the overlaps of the 1 unreached cases' balls not counted (more than 1 cases)"),
            "{}",
            capped.summary
        );
        assert_eq!((capped.batch.residuals.clone(), capped.taken_seeds), (found.batch.residuals.clone(), found.taken_seeds));
        assert_sector_rules(&found, solver.ordering(), top, &[]);
        assert_eq!(sector_against_rustred(&sources, top, None, &ordered, 3, &[]), (1, 1));
        let family = level_banana().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<15>::from_family_with_lorentz(&family, false).unwrap();
        let mut top = [false; 15];
        top[..6].iter_mut().for_each(|a| *a = true);
        let corner = top.map(i16::from);
        let solver = sector_solver(&sources, top, None, &[]);
        let found = sector_search(&sources, solver.ordering(), &[corner], 2, &[], false);
        assert_eq!((found.depth, found.taken_seeds), (None, found.seeds), "{}", found.summary);
        assert_eq!((found.batch.residuals, found.exact_trace_rows), (vec![corner], 0));
        assert!(found.summary.contains(", 1 cases unreached with their own balls of radius 2 taken, "), "{}", found.summary);
        assert_eq!(found.overlapping, Some(0), "every seed taken: {}", found.summary);
        assert!(!found.summary.contains("overlap"), "{}", found.summary);
        assert_eq!(sector_against_rustred(&sources, top, None, &[corner], 2, &[]), (0, 0));
    }

    #[test]
    fn the_sector_seeds_are_rustreds_balls() {
        // One case at the corner of a two-line sector in three slots: depth 1
        // moves one dot up or the numerator down.
        let seeds = sector_seeds(&[[1, 1, 0]], 1, [false; 3]);
        assert_eq!(seeds, vec![[1, 1, -1], [1, 1, 0], [1, 2, 0], [2, 1, 0]]);
        // A frozen axis never moves; a second case adds only new seeds.
        let seeds = sector_seeds(&[[1, 1, 0], [2, 1, 0]], 1, [false, false, true]);
        assert_eq!(seeds, vec![[1, 1, 0], [1, 2, 0], [2, 1, 0], [2, 2, 0], [3, 1, 0]]);
        // The ball's size at depth d with every axis one-sided: C(n + d, d).
        assert_eq!(sector_seeds(&[[1, 1, 1, 0, 0]], 3, [false; 5]).len(), 56);
    }

    /// Reduce `targets` with every level-loop search run as the parallel
    /// sector search and with none: the reference's leaves, reduced by the
    /// parallel run and composed with the reference's own expansions, give the
    /// parallel run's expansions exactly (the parallel search reaches every
    /// case RustRed solves, and perhaps more, so the parallel run is asked
    /// for the reference's leaves as well). Returns the parallel searches.
    fn parallel_sectors_compose(
        family: &crate::IntegralFamily,
        targets: &[crate::Integral],
        backend: crate::RustRedBackend,
    ) -> usize {
        use crate::reduction::ReductionBackend as _;
        let epsilon = Rational::from((1, 10));
        let run = |rows: usize, targets: &[crate::Integral]| {
            let searches = Arc::new(AtomicUsize::new(0));
            let counted = Arc::clone(&searches);
            let context = crate::RunContext {
                progress: Some(Arc::new(move |event| {
                    if let crate::Progress::Stage { name } = event {
                        assert!(!name.contains("parallel sector search declined"), "{name}");
                        if name.starts_with("parallel sector search") {
                            counted.fetch_add(1, Atomic::Relaxed);
                        }
                    }
                })),
                ..Default::default()
            };
            super::super::SECTOR_ROWS.with(|r| r.set(Some(rows)));
            let reduction = backend.reduce_at_epsilon(family, targets, &epsilon, &context);
            super::super::SECTOR_ROWS.with(|r| r.set(None));
            (reduction.unwrap(), searches.load(Atomic::Relaxed))
        };
        let (reference, none) = run(0, targets);
        assert_eq!(none, 0);
        // The parallel run reduces the reference's leaves too: it may reduce
        // a leaf RustRed's search keeps.
        let mut requested = targets.to_vec();
        for target in targets {
            for leaf in reference.expand(target).unwrap().into_keys() {
                if !requested.contains(&leaf) {
                    requested.push(leaf);
                }
            }
        }
        let (parallel, searches) = run(1, &requested);
        for target in targets {
            let direct = parallel.expand(target).unwrap();
            let mut composed = BTreeMap::<crate::Integral, Atom>::new();
            for (leaf, coefficient) in reference.expand(target).unwrap() {
                for (master, c) in parallel.expand(&leaf).unwrap() {
                    let slot = composed.entry(master).or_insert_with(Atom::new);
                    *slot = (&*slot + &coefficient * c).together().cancel();
                }
            }
            composed.retain(|_, c| !c.is_zero());
            assert_eq!(direct.keys().collect::<Vec<_>>(), composed.keys().collect::<Vec<_>>(), "{target:?}");
            for (master, coefficient) in &direct {
                assert!((coefficient - &composed[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
            }
        }
        searches
    }

    #[test]
    fn level_loops_with_parallel_sector_searches_reduce_like_rustreds() {
        use crate::Integral;
        let sunrise = [Integral(vec![2, 2, 1, 0, 0]), Integral(vec![1, 1, 1, -2, 0]), Integral(vec![2, 1, 1, -1, -1])];
        for workers in [1, 4] {
            for bubble_subloops in [false, true] {
                let backend = crate::RustRedBackend { native_workers: workers, bubble_subloops, ..Default::default() };
                assert!(parallel_sectors_compose(&level_sunrise(), &sunrise, backend) > 0);
            }
        }
        let mut corner = vec![1i16; 6];
        corner.extend([0; 9]);
        let mut dotted = corner.clone();
        dotted[2] = 2;
        let banana = [Integral(corner), Integral(dotted)];
        for bubble_subloops in [false, true] {
            let backend = crate::RustRedBackend { native_workers: 4, bubble_subloops, ..Default::default() };
            assert!(parallel_sectors_compose(&level_banana(), &banana, backend) > 0);
        }
    }

    // -----------------------------------------------------------------------
    // Review Z adversarial tests.

    /// Review Z: with `envelope: None`, a level loop whose searches cross
    /// `SECTOR_ROWS` runs `reduce_sector`, whose larger (un-switched) seed set
    /// may reach cases RustRed's search leaves as residuals. Report the
    /// masters (union of the targets' expansion keys) of RustRed's level loop
    /// and of the parallel one on the same targets, and the cases each
    /// parallel search reached; assert both reductions are exact (compose).
    #[test]
    fn review_z_default_mode_masters_with_parallel_sector_searches() {
        use crate::reduction::ReductionBackend as _;
        use crate::Integral;
        let epsilon = Rational::from((1, 10));
        let run = |family: &crate::IntegralFamily,
                   targets: &[Integral],
                   backend: &crate::RustRedBackend,
                   rows: usize| {
            let lines = Arc::new(Mutex::new(Vec::<String>::new()));
            let seen = Arc::clone(&lines);
            let context = crate::RunContext {
                progress: Some(Arc::new(move |event| {
                    if let crate::Progress::Stage { name } = event
                        && name.starts_with("parallel sector search")
                    {
                        seen.lock().unwrap().push(name);
                    }
                })),
                ..Default::default()
            };
            super::super::SECTOR_ROWS.with(|r| r.set(Some(rows)));
            let reduction = backend.reduce_at_epsilon(family, targets, &epsilon, &context);
            super::super::SECTOR_ROWS.with(|r| r.set(None));
            let reduction = reduction.unwrap();
            let masters: BTreeSet<Integral> = targets
                .iter()
                .flat_map(|t| reduction.expand(t).unwrap().into_keys())
                .collect();
            let lines = lines.lock().unwrap().clone();
            (masters, lines)
        };
        let sunrise = [
            Integral(vec![2, 2, 1, 0, 0]),
            Integral(vec![1, 1, 1, -2, 0]),
            Integral(vec![2, 1, 1, -1, -1]),
        ];
        let mut corner = vec![1i16; 6];
        corner.extend([0; 9]);
        let mut dotted = corner.clone();
        dotted[2] = 2;
        let banana = [Integral(corner), Integral(dotted)];
        let mut differ = 0;
        for (name, family, targets) in [
            ("sunrise", level_sunrise(), &sunrise[..]),
            ("banana", level_banana(), &banana[..]),
        ] {
            for bubble_subloops in [false, true] {
                let backend = crate::RustRedBackend {
                    native_workers: 4,
                    bubble_subloops,
                    ..Default::default()
                };
                let (reference, none) = run(&family, targets, &backend, 0);
                assert!(none.is_empty());
                let (parallel, lines) = run(&family, targets, &backend, 1);
                let reached: usize = lines
                    .iter()
                    .filter_map(|l| l.split(" cases reached").next()?.rsplit(' ').next()?.parse::<usize>().ok())
                    .sum();
                eprintln!(
                    "REVIEWZ {name} bubble={bubble_subloops}: RustRed masters {} {:?}; parallel masters {} {:?}; {} parallel searches, {reached} cases reached",
                    reference.len(),
                    reference,
                    parallel.len(),
                    parallel,
                    lines.len()
                );
                differ += usize::from(reference != parallel);
                assert!(parallel_sectors_compose(&family, targets, backend) > 0);
            }
        }
        eprintln!("REVIEWZ default-mode master sets differ in {differ} of 4 runs");
    }

    /// Review Z M1(b): `RustRedBackend::identity` includes the parallel sector
    /// threshold whenever it is nonzero and omits it when disabled (`0`),
    /// while preserving suffix expectations for backward-frontier overrides.
    #[test]
    fn review_z_backend_identity_isolates_parallel_sector_threshold() {
        use crate::reduction::ReductionBackend as _;
        let backend = crate::RustRedBackend::default();
        super::super::SECTOR_ROWS.with(|r| r.set(Some(0)));
        let disabled = backend.identity();
        super::super::SECTOR_ROWS.with(|r| r.set(Some(16_384)));
        let enabled = backend.identity();
        let mut with_frontier = backend.clone();
        with_frontier.max_backward_frontier = 64;
        let enabled_frontier = with_frontier.identity();
        super::super::SECTOR_ROWS.with(|r| r.set(None));
        assert!(!disabled.contains(":parallel-sectors-v1="), "{disabled}");
        assert!(enabled.contains(":parallel-sectors-v1=16384"), "{enabled}");
        assert_ne!(disabled, enabled);
        assert_eq!(enabled_frontier, format!("{enabled}:backward-frontier-v1=64"));
    }

    /// What one reduction of [`level_sunrise`] reported about its level
    /// loop's parametric pass and parallel sector searches.
    #[derive(Debug, Default)]
    struct LevelPasses {
        /// `ParametricReduction` events: one per sector pass of the bank.
        parametric: usize,
        /// Their applied rules.
        applied: usize,
        /// Sectors handed to `prepare_level`'s concurrent preparation.
        prepared_sectors: usize,
        /// Rows of each parallel sector search, in order.
        parallel_rows: Vec<usize>,
        /// Line counts of the parametric banks built.
        banks_built: Vec<usize>,
        /// Envelopes that declined.
        declined: usize,
        /// The batches the level loop screened and searched, in order.
        batches: Vec<super::super::level_hooks::Batch>,
        /// The envelope's stages.
        stages: Vec<String>,
    }

    /// Review E1 L3: in every level, each sector the parametric skip
    /// screened as crossing into the parallel sector search was screened in
    /// the job loop's own batches, as both production call sites cut them:
    /// its screened batches are the first batches the job loop searched, in
    /// order (each compared as a set: the screen sees a sector of a single
    /// batch unsorted). Returns how many sectors it compared.
    fn assert_screened_in_job_batches(batches: &[super::super::level_hooks::Batch]) -> usize {
        let set = |cases: &Vec<Vec<i16>>| cases.iter().cloned().collect::<BTreeSet<_>>();
        let mut compared = 0;
        let mut rest = batches;
        while !rest.is_empty() {
            // One level: its screened batches, then its job batches.
            let screens = rest.iter().take_while(|b| b.crossed.is_some()).count();
            let jobs = rest[screens..].iter().take_while(|b| b.crossed.is_none()).count();
            let (screened, searched) = (&rest[..screens], &rest[screens..screens + jobs]);
            rest = &rest[screens + jobs..];
            let skipped: BTreeSet<&Vec<bool>> =
                screened.iter().filter(|b| b.crossed == Some(true)).map(|b| &b.sector).collect();
            for sector in skipped {
                let cut = |batches: &[super::super::level_hooks::Batch]| -> Vec<BTreeSet<Vec<i16>>> {
                    batches.iter().filter(|b| &b.sector == sector).map(|b| set(&b.cases)).collect()
                };
                let (screened, searched) = (cut(screened), cut(searched));
                assert!(
                    searched.len() >= screened.len() && searched[..screened.len()] == screened[..],
                    "{sector:?}: screened {screened:?}, searched {searched:?}"
                );
                compared += 1;
            }
        }
        compared
    }

    /// [`level_sunrise`] reduced with `parametric_rules`, the parallel sector
    /// threshold `rows`, `workers` and an optional envelope, and what its
    /// level loop reported.
    fn level_passes(
        rows: usize,
        workers: usize,
        envelope: Option<EnvelopeOptions>,
        requested: &[crate::Integral],
    ) -> (crate::reduction::Reduction, LevelPasses) {
        use crate::reduction::ReductionBackend as _;
        let seen = Arc::new(Mutex::new(LevelPasses::default()));
        let record = Arc::clone(&seen);
        let backend = crate::RustRedBackend {
            native_workers: workers,
            parametric_rules: true,
            max_sector_batch: 3,
            envelope,
            ..Default::default()
        };
        let context = crate::RunContext {
            progress: Some(Arc::new(move |event| {
                let mut seen = record.lock().unwrap();
                match event {
                    crate::Progress::ParametricReduction { applied, .. } => {
                        seen.parametric += 1;
                        seen.applied += applied;
                    }
                    crate::Progress::Stage { name } => {
                        let number_after = |prefix: &str| {
                            let rest = &name[name.find(prefix)? + prefix.len()..];
                            rest.split(|c: char| !c.is_ascii_digit()).next()?.parse::<usize>().ok()
                        };
                        if name.starts_with("envelope") {
                            seen.stages.push(name.clone());
                        }
                        if name.starts_with("envelope declined") {
                            seen.declined += 1;
                        } else if name.starts_with("parallel sector search") {
                            seen.parallel_rows.push(number_after("seeds, ").unwrap());
                        } else if name.starts_with("level parametric preparation") {
                            seen.prepared_sectors += number_after("preparation: ").unwrap();
                        }
                    }
                    _ => {}
                }
            })),
            ..Default::default()
        };
        let epsilon = Rational::from((1, 10));
        let (reduction, observed) = super::super::level_hooks::with(false, None, || {
            super::super::SECTOR_ROWS.with(|r| r.set(Some(rows)));
            let reduction = backend.reduce_at_epsilon(&level_sunrise(), requested, &epsilon, &context);
            super::super::SECTOR_ROWS.with(|r| r.set(None));
            reduction.unwrap()
        });
        let mut passes = std::mem::take(&mut *seen.lock().unwrap());
        passes.banks_built = observed.banks_built;
        passes.batches = observed.batches;
        (reduction, passes)
    }

    /// `actual` reduces each target exactly as `reference` composed with
    /// `actual`'s reductions of `reference`'s leaves.
    fn assert_reduces_like(reference: &crate::reduction::Reduction, actual: &crate::reduction::Reduction, targets: &[crate::Integral]) {
        for target in targets {
            let direct = actual.expand(target).unwrap();
            let mut composed = BTreeMap::<crate::Integral, Atom>::new();
            for (leaf, coefficient) in reference.expand(target).unwrap() {
                for (master, c) in actual.expand(&leaf).unwrap() {
                    let slot = composed.entry(master).or_insert_with(Atom::new);
                    *slot = (&*slot + &coefficient * c).together().cancel();
                }
            }
            composed.retain(|_, c| !c.is_zero());
            assert_eq!(direct.keys().collect::<Vec<_>>(), composed.keys().collect::<Vec<_>>(), "{target:?}");
            for (master, coefficient) in &direct {
                assert!((coefficient - &composed[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
            }
        }
    }

    /// D5a: only a bounded envelope's leftover leaves skip the parametric
    /// bank on sectors whose concrete `max_sector_batch` batches go to the
    /// parallel sector search. Without an envelope (four-loop `D186`/`D187`)
    /// the bank stays the primary reducer even when every batch crosses the
    /// threshold (`rows = 1`: `seeds * rows_per_seed >= 1` always): the same
    /// bank passes, rules applied, banks built and reductions as with the
    /// parallel sector search off.
    #[test]
    fn parametric_searches_skip_only_envelope_leftovers_routed_to_parallel_sector_search() {
        use crate::Integral;
        let targets = [
            Integral(vec![2, 2, 1, 0, 0]),
            Integral(vec![1, 1, 1, -2, 0]),
            Integral(vec![2, 1, 1, -1, -1]),
        ];
        let (reference, off) = level_passes(0, 1, None, &targets);
        assert!(off.parametric > 0 && off.applied > 0, "{off:?}");
        assert!(off.parallel_rows.is_empty(), "{off:?}");
        let mut requested = targets.to_vec();
        for target in &targets {
            for leaf in reference.expand(target).unwrap().into_keys() {
                if !requested.contains(&leaf) {
                    requested.push(leaf);
                }
            }
        }
        for workers in [1, 4] {
            // Without an envelope nothing skips, however low the threshold.
            let (plain_off, plain) = level_passes(0, workers, None, &requested);
            assert!(plain.parametric > 0, "workers={workers}: {plain:?}");
            for rows in [1, 2, 64] {
                let (routed, passes) = level_passes(rows, workers, None, &requested);
                assert_eq!(
                    (passes.parametric, passes.applied, passes.prepared_sectors, &passes.banks_built),
                    (plain.parametric, plain.applied, plain.prepared_sectors, &plain.banks_built),
                    "envelope: None must never skip the bank (workers={workers}, rows={rows})"
                );
                for target in &requested {
                    let (a, b) = (routed.expand(target).unwrap(), plain_off.expand(target).unwrap());
                    assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
                    for (master, c) in &a {
                        assert!((c - &b[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
                    }
                }
            }
            // A bounded envelope's leftover leaves reach the level loop and
            // its bank with the parallel sector search off ...
            let envelope = EnvelopeOptions {
                dots: 0,
                rank: 0,
                ..Default::default()
            };
            let (_, kept) = level_passes(0, workers, Some(envelope.clone()), &requested);
            assert!(kept.parametric > 0 && kept.parallel_rows.is_empty(), "workers={workers}: {kept:?}");
            assert!(!kept.banks_built.is_empty(), "workers={workers}: {kept:?}");
            // ... and skip it entirely when every batch crosses the threshold.
            let (all, skipped) = level_passes(1, workers, Some(envelope.clone()), &requested);
            assert_eq!(
                (skipped.parametric, skipped.applied, skipped.prepared_sectors),
                (0, 0, 0),
                "workers={workers}: {skipped:?}"
            );
            assert!(skipped.banks_built.is_empty(), "workers={workers}: {skipped:?}");
            assert!(!skipped.parallel_rows.is_empty(), "workers={workers}: {skipped:?}");
            assert!(assert_screened_in_job_batches(&skipped.batches) > 0, "workers={workers}: {skipped:?}");
            assert_reduces_like(&reference, &all, &targets);
            // Mixed: only the sectors whose largest batch reaches the largest
            // search skip; the others keep their bank pass.
            let largest = *skipped.parallel_rows.iter().max().unwrap();
            assert!(
                skipped.parallel_rows.iter().any(|&r| r < largest),
                "workers={workers}: the leftovers need batches of different sizes: {skipped:?}"
            );
            let (mixed, passes) = level_passes(largest, workers, Some(envelope), &requested);
            assert!(passes.parametric > 0 && passes.parametric < kept.parametric, "workers={workers}: {passes:?} vs {kept:?}");
            assert!(passes.banks_built.len() < kept.banks_built.len(), "workers={workers}: {passes:?} vs {kept:?}");
            assert!(passes.parallel_rows.contains(&largest), "workers={workers}: {passes:?}");
            assert!(assert_screened_in_job_batches(&passes.batches) > 0, "workers={workers}: {passes:?}");
            assert_reduces_like(&reference, &mixed, &targets);
        }
    }

    /// Review E2a M3, E7.4: a rank outlier end to end. The level sunrise's
    /// rank-3 `[1, 1, 1, -2, -1]` would raise every sector of a `per_sector`
    /// box to rank 3 for 1 of 4 targets: `reduce` leaves it out of the box
    /// when the box of the others has at most half the equations of a box of
    /// at least `outlier_equations` (here 0), or when only the box of the
    /// others fits `max_equations`, and says so. After the box's rules are
    /// made, the outlier is reduced over an extension of the box by its
    /// rectangle ([`reduce_outliers`]), exactly, which is undone before the
    /// box is kept: the box offered for keeping holds no seed above the box's
    /// rank 1. When the extension declines (above `max_equations`, or the
    /// test switch [`OUTLIER_FAULT`] once its rows are eliminated, as when
    /// its exact replay would not fit in memory), the box's own rules stand
    /// and the outlier gets no rule and stays pending: its sector keeps its
    /// parametric search where every other sector skips it (`rows = 1`), so
    /// the level loop reduces it as without an envelope. With no outlier
    /// allowed (`outlier_targets` and `outlier_per_mille` 0) the box takes
    /// it and nothing stays pending. Every case reduces as without an
    /// envelope.
    #[test]
    fn a_rank_outlier_is_reduced_over_its_rectangle_or_left_to_the_level_loop() {
        use crate::Integral;
        let outlier = Integral(vec![1, 1, 1, -2, -1]);
        let targets = [
            Integral(vec![2, 2, 1, 0, 0]),
            Integral(vec![2, 1, 1, -1, 0]),
            Integral(vec![1, 1, 1, -1, 0]),
            outlier.clone(),
        ];
        let (reference, _) = level_passes(0, 1, None, &targets);
        let envelope = |max_equations: usize, outlier_equations: usize, outlier_targets: usize| EnvelopeOptions {
            dots: 0,
            rank: 0,
            max_equations,
            per_sector: true,
            outlier_targets,
            outlier_equations,
            ..Default::default()
        };
        let left_line = |passes: &LevelPasses| passes.stages.iter().find(|s| s.contains(" are left out of the box, ")).cloned();
        let number_after = |line: &str, prefix: &str| -> u128 {
            let rest = &line[line.find(prefix).unwrap_or_else(|| panic!("{prefix:?} in {line}")) + prefix.len()..];
            rest.split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
        };
        let reduced_line = |passes: &LevelPasses| {
            passes
                .stages
                .iter()
                .find(|s| s.starts_with("envelope: 1 of 1 outliers reduced over an extension of the box by their rectangles ("))
                .cloned()
        };
        let declined_line = |passes: &LevelPasses| {
            passes.stages.iter().find(|s| s.starts_with("envelope: the outliers' extension of the box declined (")).cloned()
        };
        let holds = |b: &super::super::level_hooks::Batch| b.cases.contains(&outlier.0);
        // The boxes this thread offered to keep (`workers = 1` runs the
        // envelope on it): none holds a seed above the box's rank 1.
        let stored_rank = || kept::STORED.with_borrow_mut(std::mem::take).iter().map(|s| s.seed_rank).max();
        for workers in [1, 4] {
            // Halves: the box of the others has at most half the equations;
            // the outlier is reduced over its rectangle.
            kept::STORED.with_borrow_mut(Vec::clear);
            let (halved, passes) = level_passes(1, workers, Some(envelope(3_000_000, 0, 8)), &targets);
            let line = left_line(&passes).unwrap_or_else(|| panic!("workers={workers}: {:?}", passes.stages));
            assert!(
                line.starts_with("envelope: 1 of 4 targets, of rank 3 and more, e.g. [1, 1, 1, -2, -1], are left out of the box, for an extension of it by their rectangles once its rules are made: "),
                "{line}"
            );
            let (others, full) = (number_after(&line, "the box of the others has "), number_after(&line, ", of all "));
            assert!(others > 0 && 2 * others <= full, "{line}");
            let reduced = reduced_line(&passes).unwrap_or_else(|| panic!("workers={workers}: {:?}", passes.stages));
            assert!(number_after(&reduced, "by their rectangles (") > 0, "{reduced}");
            // The rectangle's equations, widened by a slot at a time until
            // the outlier leads a pivot (a stage line each time): fewer than
            // the outlier's whole rank.
            let widened = number_after(&reduced, " seeds, widened by ");
            let rectangle = number_after(&reduced, &format!(" seeds, widened by {widened}, "));
            assert!(rectangle < full, "{reduced}");
            let rounds = passes.stages.iter().filter(|s| s.starts_with("envelope: the outliers' rectangles")).count();
            assert_eq!(rounds as u128, widened + 1, "{:?}", passes.stages);
            // The box's targets are the 3 others, of rank 1 at most; the
            // summary tells the outlier's reduction, and none is left.
            let summary = passes.stages.iter().find(|s| s.starts_with("envelope dots")).expect("a summary");
            assert!(summary.contains(", rank <= 1") && summary.contains(": 3 targets, "), "{summary}");
            assert!(summary.contains("; 1 of 1 outliers reduced over an extension of the box by their rectangles"), "{summary}");
            assert!(!summary.contains("left to the level loop"), "{summary}");
            assert!(!passes.batches.iter().any(holds), "workers={workers}: {:?}", passes.batches);
            if workers == 1 {
                assert_eq!(stored_rank(), Some(1), "workers={workers}");
            }
            assert_reduces_like(&reference, &halved, &targets);
            // Declined once its rows are eliminated: undone, and the
            // outlier is left to the level loop with its parametric search.
            OUTLIER_FAULT.set(true);
            let (faulted, passes) = level_passes(1, workers, Some(envelope(3_000_000, 0, 8)), &targets);
            OUTLIER_FAULT.set(false);
            let declined = declined_line(&passes).unwrap_or_else(|| panic!("workers={workers}: {:?}", passes.stages));
            assert!(
                declined.contains("(a test fault after ") && declined.ends_with("; 1 targets of rank 3 and more go to the level loop"),
                "{declined}"
            );
            let summary = passes.stages.iter().find(|s| s.starts_with("envelope dots")).expect("a summary");
            assert!(
                summary.contains(&format!("; 1 targets of rank 3 and more left to the level loop (the box of every target has {full} equations)")),
                "{summary}"
            );
            assert!(!passes.batches.iter().any(|b| b.crossed.is_some() && holds(b)), "workers={workers}: {:?}", passes.batches);
            assert!(passes.parametric > 0 && !passes.banks_built.is_empty(), "workers={workers}: {passes:?}");
            if workers == 1 {
                assert_eq!(stored_rank(), Some(1), "workers={workers}");
            }
            assert_reduces_like(&reference, &faulted, &targets);
            // Fits: only the box of the others fits `max_equations`, and
            // the extension declines.
            let others = usize::try_from(others).unwrap();
            let (fitted, passes) = level_passes(1, workers, Some(envelope(others, usize::MAX, 8)), &targets);
            assert_eq!(left_line(&passes), Some(line), "workers={workers}");
            let declined = declined_line(&passes).unwrap_or_else(|| panic!("workers={workers}: {:?}", passes.stages));
            assert!(declined.contains("(the extended box would have ") && declined.contains(&format!("above max_equations = {others})")), "{declined}");
            assert_eq!(reduced_line(&passes), None, "workers={workers}");
            assert!(passes.parametric > 0, "workers={workers}: {passes:?}");
            assert_reduces_like(&reference, &fitted, &targets);
            // Neither: a box of the others below the threshold that fits
            // with the outlier keeps it.
            let (_, passes) = level_passes(1, workers, Some(envelope(3_000_000, usize::MAX, 8)), &targets);
            assert_eq!(left_line(&passes), None, "workers={workers}: {:?}", passes.stages);
            // No outlier allowed: the box takes it, and no level sector
            // keeps a parametric search.
            let (taken, passes) = level_passes(1, workers, Some(envelope(3_000_000, 0, 0)), &targets);
            assert_eq!(left_line(&passes), None, "workers={workers}: {:?}", passes.stages);
            let summary = passes.stages.iter().find(|s| s.starts_with("envelope dots")).expect("a summary");
            assert!(summary.contains(", rank <= 3") && summary.contains(": 4 targets, "), "{summary}");
            assert!(!passes.batches.iter().any(holds), "workers={workers}: {:?}", passes.batches);
            assert_eq!(passes.parametric, 0, "workers={workers}: {passes:?}");
            assert_reduces_like(&reference, &taken, &targets);
        }
    }

    /// Fix 1 (D0434): the leaves a rank outlier's rule reaches outside its
    /// box or on its face, at most at the box's rank, are settled inside the
    /// box by leaf rectangles at their own rank ([`settle_outlier_leaves`])
    /// before the level loop gets them. On the two massive sunrises the
    /// outlier `[1, 1, 1, -2, -2]` beside `[1, 1, 1, 0, 0]` (a box of rank 0
    /// and one dot) reaches six leaves that are not the box's, three of them
    /// outside it or on its face at rank 0: the sunrises' masters there,
    /// which no rectangle reduces. Their rectangles check them one dot beyond,
    /// at their own rank, so with `masters` all three are kept as masters
    /// without a sector search and none goes to the level loop to be
    /// searched; with the test switch [`OUTLIER_LEAVES_UNSETTLED`] they go to
    /// the level loop as before. Without `masters` nothing is checked, the
    /// round leaves as many leaves to the level loop and is undone. The box
    /// offered for keeping is the same with and without the rectangles (they
    /// are undone before it is kept), and every call reduces as the closure
    /// does: no leaf is kept as a master unchecked.
    #[test]
    fn an_outliers_leaves_at_the_box_rank_are_settled_inside_the_box() {
        use crate::Integral;
        let targets = [Integral(vec![1, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -2, -2])];
        let options = |widenings: u8, masters: bool| EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings,
            max_equations: 3_000_000,
            per_sector: true,
            outlier_targets: 8,
            outlier_equations: 0,
            masters,
            ..Default::default()
        };
        let kept = |round: &Round| {
            round
                .stages
                .iter()
                .filter_map(|s| s.strip_prefix("envelope: ")?.split_once(" leaves inside its box kept as masters")?.0.parse::<usize>().ok())
                .sum::<usize>()
        };
        let settled_line = |round: &Round| {
            round
                .stages
                .iter()
                .find(|s| s.starts_with("envelope: the outliers' 3 leaves outside the box or on its face settled inside it by leaf rectangles at their own rank ("))
                .cloned()
        };
        let reached = "6 of them not the box's; outside by (lines, dots, rank): (2, 0, 0) x 3, (3, 1, 0) x 3";
        for (f, family) in [level_sunrise(), rank1_sunrise()].iter().enumerate() {
            for (w, widenings) in [0u8, 2].into_iter().enumerate() {
                let at = |k: i64| Rational::from((1, 7101 + 40 * f as i64 + 8 * w as i64 + k));
                let settled = targets_round(family, &targets, &at(0), options(widenings, true));
                let line = settled_line(&settled).unwrap_or_else(|| panic!("f={f} w={widenings}: {:?}", settled.stages));
                assert!(
                    line.contains("round 1: ")
                        && line.contains("3 -> 0 leaves for the level loop, 3 checked by their rectangles")
                        && line.contains("): 0 of them reduced, no rules; 3 leaves not the box's checked by their rectangles, 0 go to the level loop; "),
                    "{line}"
                );
                assert!(settled.stages.iter().any(|s| s.starts_with("envelope: 1 of 1 outliers reduced over an extension") && s.ends_with(reached)), "{:?}", settled.stages);
                assert!(settled.summary().contains("; the outliers' 3 leaves outside the box or on its face settled inside it "), "{}", settled.summary());
                // As before: the leaves go to the level loop.
                OUTLIER_LEAVES_UNSETTLED.set(true);
                let unsettled = targets_round(family, &targets, &at(1), options(widenings, true));
                OUTLIER_LEAVES_UNSETTLED.set(false);
                assert_eq!(settled_line(&unsettled), None, "f={f} w={widenings}");
                assert!(!unsettled.stages.iter().any(|s| s.contains("settled inside it")), "{:?}", unsettled.stages);
                assert_eq!(kept(&settled), kept(&unsettled) + 3, "{:?} against {:?}", settled.stages, unsettled.stages);
                assert_eq!(settled.stored, unsettled.stored, "f={f} w={widenings}");
                // Without `masters`: nothing checked, the round undone.
                let bare = targets_round(family, &targets, &at(2), options(widenings, false));
                let declined = bare
                    .stages
                    .iter()
                    .find(|s| s.starts_with("envelope: the outliers' 3 leaves outside the box or on its face are not settled inside it ("))
                    .unwrap_or_else(|| panic!("f={f} w={widenings}: {:?}", bare.stages));
                assert!(
                    declined.contains("3 -> 3 leaves for the level loop, 0 checked by their rectangles, undone)") && declined.ends_with("; they go to the level loop"),
                    "{declined}"
                );
                assert_eq!(kept(&bare), 0);
            }
        }
    }

    /// Review E7 M3 and M2: Fix 1's merge of the settled leaves' rules. As
    /// in [`an_outliers_leaves_at_the_box_rank_are_settled_inside_the_box`],
    /// the outlier `[1, 1, 1, -2, -2]` beside `[1, 1, 1, 0, 0]` reaches the
    /// sunrises' two-line masters, which no rectangle reduces; with the test
    /// switch [`OUTLIER_GOAL_EXTRA`] its settlement's goal holds reducible
    /// leaves as well, `[0, 2, 1, 0, 0]` alone or `[2, 2, 1, 0, 0]` and
    /// `[1, 1, 3, 0, 0]`. Their rectangles reduce them, so the settlement's
    /// rules are merged ([`merge_rules`]): the F_p reconstruction's
    /// (`Mode::Force`) for the reduced leaves only, the exact replay's
    /// (`Mode::Off`) for every structural pivot on the way (11 for the
    /// pair). On both paths no rule's target is left a leaf or a presumed
    /// master, the three dotted leaves the rectangles checked join the
    /// interior, and the interior (the presumed masters) is the same. With
    /// [`BOX_LEAF_EXTRA`], a leaf the box kept as a presumed master
    /// (`[1, 2, 2, 0, 0]` or `[2, 1, 2, 0, 0]`) is a pivot of the extended
    /// box, with a rule from the exact replay only: it is no presumed master
    /// on either path (M2), the F_p path leaving it to the level loop, and
    /// every call reduces as the closure does.
    #[test]
    fn an_outliers_settled_rules_are_merged_and_both_paths_keep_the_same_masters() {
        use crate::Integral;
        use reconstruct::Mode;
        let targets = [Integral(vec![1, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -2, -2])];
        let options = || EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings: 0,
            max_equations: 3_000_000,
            per_sector: true,
            outlier_targets: 8,
            outlier_equations: 0,
            masters: true,
            ..Default::default()
        };
        let masters: Vec<Vec<i16>> = vec![vec![1, 1, 1, 0, 0], vec![1, 1, 2, 0, 0], vec![1, 2, 1, 0, 0], vec![2, 1, 1, 0, 0]];
        let pair = vec![vec![1, 1, 3, 0, 0], vec![2, 2, 1, 0, 0]];
        let cases: [(Vec<Vec<i16>>, Vec<Vec<i16>>, usize); 4] = [
            (vec![vec![0, 2, 1, 0, 0]], vec![], 1),
            (pair.clone(), vec![], 11),
            (pair.clone(), vec![vec![1, 2, 2, 0, 0]], 11),
            (pair, vec![vec![2, 1, 2, 0, 0]], 11),
        ];
        let mut k = 0i64;
        for (f, family) in [level_sunrise(), rank1_sunrise()].iter().enumerate() {
            for (goal, boxed, exact_rules) in &cases {
                let mut kept = Vec::new();
                for mode in [Mode::Force, Mode::Off] {
                    k += 1;
                    let case = format!("f={f} goal={goal:?} boxed={boxed:?} {mode:?}");
                    SETTLED.with_borrow_mut(|record| *record = None);
                    OUTLIER_GOAL_EXTRA.with_borrow_mut(|extra| extra.clone_from(goal));
                    BOX_LEAF_EXTRA.with_borrow_mut(|extra| extra.clone_from(boxed));
                    reconstruct::TEST_MODE.set(Some(mode));
                    let round = targets_round(family, &targets, &Rational::from((1, 7301 + k)), options());
                    reconstruct::TEST_MODE.set(None);
                    OUTLIER_GOAL_EXTRA.with_borrow_mut(Vec::clear);
                    BOX_LEAF_EXTRA.with_borrow_mut(Vec::clear);
                    let line = round
                        .stages
                        .iter()
                        .find(|s| s.contains(" settled inside it by leaf rectangles at their own rank ("))
                        .unwrap_or_else(|| panic!("{case}: {:?}", round.stages));
                    let how = match mode {
                        Mode::Force => format!("): {0} of them reduced, {0} rules by F_p reconstruction (", goal.len()),
                        _ => format!("): {} of them reduced, {exact_rules} rules from exact rows (", goal.len()),
                    };
                    assert!(line.contains(&how) && line.contains("3 leaves not the box's checked by their rectangles"), "{case}: {line}");
                    let [merged, pivoted, checked, interior, leaves] = SETTLED.with_borrow_mut(Option::take).unwrap_or_else(|| panic!("{case}"));
                    // The rules merged: the goal's, and on the exact path
                    // every structural pivot's on the way.
                    match mode {
                        Mode::Force => assert_eq!(&merged, goal, "{case}"),
                        _ => {
                            assert_eq!(merged.len(), *exact_rules, "{case}: {merged:?}");
                            assert!(goal.iter().chain(boxed).all(|p| merged.contains(p)), "{case}: {merged:?}");
                        }
                    }
                    assert!(!merged.iter().any(|p| leaves.contains(p) || interior.contains(p)), "{case}: {merged:?} against {leaves:?}");
                    // The box's leaf the extended box reduces is a pivot on
                    // both paths, and no presumed master on either (M2); the
                    // F_p path leaves it to the level loop.
                    assert_eq!(&pivoted, boxed, "{case}");
                    assert!(!boxed.iter().any(|p| interior.contains(p)), "{case}: {interior:?}");
                    assert_eq!(boxed.iter().all(|p| leaves.contains(p)), mode == Mode::Force || boxed.is_empty(), "{case}: {leaves:?}");
                    // The checked leaves join the interior, a part of the
                    // leaves.
                    assert_eq!(checked, masters[1..], "{case}");
                    assert!(checked.iter().all(|p| interior.contains(p)) && interior.iter().all(|p| leaves.contains(p)), "{case}: {interior:?} {leaves:?}");
                    kept.push(interior);
                }
                assert_eq!(kept[0], masters, "f={f} goal={goal:?} boxed={boxed:?}");
                assert_eq!(kept[0], kept[1], "f={f} goal={goal:?} boxed={boxed:?}");
            }
        }
    }

    /// E11 (Fix 2): [`cheapest_first`] orders the leaves by what each one's
    /// rectangle adds alone (ties in the leaves' order) and takes the
    /// longest prefix whose rectangles fit together, their overlaps counted
    /// once; `None` when not even the cheapest fits.
    #[test]
    fn cheapest_first_takes_the_longest_prefix_of_the_cheapest_leaves_that_fits() {
        // Each leaf's rectangle as a set of seeds; leaf 3's holds 0's and 1's.
        let seeds_of = |leaf: u32| -> Vec<u32> {
            match leaf {
                0 => (0..10).collect(),
                1 => (5..8).collect(),
                2 => vec![100],
                3 => (0..30).collect(),
                4 => (200..240).collect(),
                5 | 6 => vec![300 + leaf],
                _ => Vec::new(),
            }
        };
        let alone = |leaf: u32| seeds_of(leaf).len();
        let together = |leaves: &[u32]| leaves.iter().flat_map(|&leaf| seeds_of(leaf)).collect::<HashSet<u32>>().len();
        let leaves = [4, 3, 0, 1, 2];
        let take = |cap: usize| cheapest_first(&leaves, &alone, &together, &|&n: &usize| n <= cap);
        // Cheapest first: 2 (1 seed), 1 (3), 0 (10), 3 (30), 4 (40); the
        // prefixes add 1, 4, 11, 31 (3 holds 0 and 1) and 71 seeds.
        assert_eq!(take(71), Some((vec![2, 1, 0, 3, 4], 71)));
        assert_eq!(take(70), Some((vec![2, 1, 0, 3], 31)));
        assert_eq!(take(31), Some((vec![2, 1, 0, 3], 31)));
        assert_eq!(take(30), Some((vec![2, 1, 0], 11)));
        assert_eq!(take(4), Some((vec![2, 1], 4)));
        assert_eq!(take(1), Some((vec![2], 1)));
        assert_eq!(take(0), None);
        // Ties in the leaves' order.
        assert_eq!(cheapest_first(&[6, 5, 2], &alone, &together, &|&n: &usize| n <= 2), Some((vec![2, 5], 2)));
        assert_eq!(cheapest_first(&[] as &[u32], &alone, &together, &|_: &usize| true), None);
    }

    /// E11 (Fix 2): a settlement round whose rectangles together exceed its
    /// equation bound takes its leaves cheapest first, as many as fit
    /// ([`cheapest_first`]), instead of giving the round up. As in
    /// [`an_outliers_settled_rules_are_merged_and_both_paths_keep_the_same_masters`],
    /// the outlier `[1, 1, 1, -2, -2]` beside `[1, 1, 1, 0, 0]` reaches the
    /// sunrises' three dotted three-line masters outside the box, and
    /// [`OUTLIER_GOAL_EXTRA`] adds the reducible `[1, 1, 3, 0, 0]` and
    /// `[2, 2, 1, 0, 0]`, five leaves to settle in all. With the
    /// settlement's bound ([`TEST_SETTLE_EQUATIONS`]) one equation below the
    /// round's, the round takes the rectangles of the three cheapest leaves
    /// only, with fewer seeds than all five, and settles as the full round
    /// does: both added leaves are reduced (by the F_p reconstruction's rules
    /// or the exact replay's) and the three masters are checked by the
    /// rectangles taken. On both paths no merged rule's target is a leaf or
    /// a presumed master, the masters checked are presumed masters, the
    /// interior is a part of the leaves, and the checked leaves and the
    /// interior are the full settlement's and the same on both paths (Review
    /// E7 M2, M3); the box offered for keeping is the unsettled call's (the
    /// round's rows are undone, `mark`/`rollback`); and every call reduces as
    /// the closure does. Below the cheapest rectangle the round is given up,
    /// and the leaves go to the level loop, as before.
    #[test]
    fn a_settlement_above_its_bound_takes_the_cheapest_leaves_that_fit() {
        use crate::Integral;
        use reconstruct::Mode;
        let targets = [Integral(vec![1, 1, 1, 0, 0]), Integral(vec![1, 1, 1, -2, -2])];
        let options = || EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings: 0,
            max_equations: 3_000_000,
            per_sector: true,
            outlier_targets: 8,
            outlier_equations: 0,
            masters: true,
            ..Default::default()
        };
        let number_after = |line: &str, prefix: &str| -> usize {
            let rest = &line[line.find(prefix).unwrap_or_else(|| panic!("{prefix:?} in {line}")) + prefix.len()..];
            rest.split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
        };
        let extra: Vec<Vec<i16>> = vec![vec![1, 1, 3, 0, 0], vec![2, 2, 1, 0, 0]];
        let dotted: Vec<Vec<i16>> = vec![vec![1, 1, 2, 0, 0], vec![1, 2, 1, 0, 0], vec![2, 1, 1, 0, 0]];
        let mut k = 0i64;
        for (f, family) in [level_sunrise(), rank1_sunrise()].iter().enumerate() {
            let mut interiors = Vec::new();
            for mode in [Mode::Force, Mode::Off] {
                let mut round_at = |bound: Option<usize>, unsettled: bool| {
                    k += 1;
                    SETTLED.with_borrow_mut(|record| *record = None);
                    OUTLIER_GOAL_EXTRA.with_borrow_mut(|goal| goal.clone_from(&extra));
                    TEST_SETTLE_EQUATIONS.set(bound);
                    OUTLIER_LEAVES_UNSETTLED.set(unsettled);
                    reconstruct::TEST_MODE.set(Some(mode));
                    let round = targets_round(family, &targets, &Rational::from((1, 7501 + k)), options());
                    reconstruct::TEST_MODE.set(None);
                    OUTLIER_LEAVES_UNSETTLED.set(false);
                    TEST_SETTLE_EQUATIONS.set(None);
                    OUTLIER_GOAL_EXTRA.with_borrow_mut(Vec::clear);
                    (round, SETTLED.with_borrow_mut(Option::take))
                };
                let case = format!("f={f} {mode:?}");
                let settled_line = |round: &Round| {
                    round
                        .stages
                        .iter()
                        .find(|s| s.starts_with("envelope: the outliers' 5 leaves outside the box or on its face settled inside it by leaf rectangles at their own rank ("))
                        .cloned()
                        .unwrap_or_else(|| panic!("{case}: {:?}", round.stages))
                };
                let settled = "; 5 -> 4 leaves for the level loop, 3 checked by their rectangles";
                let reduced = "): 2 of them reduced, ";
                let checked_line = "; 3 leaves not the box's checked by their rectangles, 4 go to the level loop; ";
                // Unbounded: one round takes all five rectangles.
                let (full, full_record) = round_at(None, false);
                let line = settled_line(&full);
                assert!(
                    line.contains("round 1: ")
                        && !line.contains("cheapest first")
                        && line.contains(settled)
                        && line.contains(reduced)
                        && line.contains(checked_line),
                    "{case}: {line}"
                );
                let (union, equations) = (number_after(&line, "round 1: "), number_after(&line, " sectors, "));
                let [_, _, full_checked, full_interior, _] = full_record.unwrap_or_else(|| panic!("{case}"));
                assert!(dotted.iter().all(|p| full_checked.contains(p) && full_interior.contains(p)), "{case}: {full_interior:?}");
                // One equation short: the three cheapest rectangles.
                let bound = equations - 1;
                let (partial, record) = round_at(Some(bound), false);
                let line = settled_line(&partial);
                let head = format!(
                    "round 1: cheapest first, the rectangles of 3 of 5 leaves (all 5: {union} seeds, {equations} equations, above max_equations = {bound}), "
                );
                assert!(
                    line.contains(&head) && line.contains(settled) && line.contains(reduced) && line.contains(checked_line),
                    "{case}: {line}"
                );
                let (some, some_equations) = (number_after(&line, &head), number_after(&line[line.find(&head).unwrap() + head.len()..], " sectors, "));
                assert!(some < union && some_equations <= bound, "{case}: {line}");
                let [merged, pivoted, checked, interior, leaves] = record.unwrap_or_else(|| panic!("{case}"));
                match mode {
                    Mode::Force => assert_eq!(merged, extra, "{case}"),
                    _ => assert!(extra.iter().all(|p| merged.contains(p)), "{case}: {merged:?}"),
                }
                assert!(!merged.iter().any(|p| leaves.contains(p) || interior.contains(p)), "{case}: {merged:?} against {leaves:?}");
                assert!(pivoted.iter().all(|p| !interior.contains(p)), "{case}: {pivoted:?} {interior:?}");
                assert!(checked.iter().all(|p| interior.contains(p)), "{case}: {checked:?} {interior:?}");
                assert!(interior.iter().all(|p| leaves.contains(p)), "{case}: {interior:?} {leaves:?}");
                assert_eq!((&checked, &interior), (&full_checked, &full_interior), "{case}");
                interiors.push(interior);
                // The round's rows are undone: the box kept is the
                // unsettled call's.
                let (unsettled, _) = round_at(None, true);
                assert!(!unsettled.stages.iter().any(|s| s.contains("settled inside it")), "{case}: {:?}", unsettled.stages);
                assert_eq!(partial.stored, unsettled.stored, "{case}");
                assert_eq!(full.stored, unsettled.stored, "{case}");
                // Below the cheapest rectangle: given up, as before.
                let (given_up, _) = round_at(Some(1), false);
                let line = given_up
                    .stages
                    .iter()
                    .find(|s| s.starts_with("envelope: the outliers' 5 leaves outside the box or on its face are not settled inside it ("))
                    .unwrap_or_else(|| panic!("{case}: {:?}", given_up.stages));
                assert!(
                    line.contains(&format!("round 1: {union} seeds in "))
                        && line.contains("above max_equations = 1, as is each of its 5 leaves' rectangles alone); they go to the level loop"),
                    "{case}: {line}"
                );
            }
            assert_eq!(interiors[0], interiors[1], "f={f}");
        }
    }

    /// Kept targets and a rank outlier above them of
    /// [`a_widening_that_would_crowd_out_the_outliers_extension_is_refused`].
    const OUTLIER_WIDENING_CANDIDATES: &[(&[[i16; 5]], [i16; 5])] = &[
        (&[[1, 1, 1, -1, 0]], [1, 1, 1, -2, -1]),
        (&[[1, 1, 1, -2, 0]], [1, 1, 1, -2, -2]),
        (&[[1, 1, 1, -1, -1]], [1, 1, 1, -2, -2]),
        (&[[1, 1, 1, -1, 0]], [1, 1, 1, -2, -2]),
        (&[[1, 1, 1, -2, -1]], [1, 1, 1, -3, -2]),
    ];

    /// E11 (Fix 1): a `per_sector` widening is taken only if the widened box
    /// and its rank outliers' extension of it ([`rectangle_seeds`] at the
    /// widened bounds, as [`reduce_outliers`] counts it) fit `max_equations`
    /// together. The outliers' rectangles take the dots the box holds, so a
    /// widening grows them too (D2096: from 6,283 seeds to 157,160, an
    /// extension that declined, after a widening that fit alone). With the
    /// bound one equation below the widened box and the outliers' extension
    /// together, the widening is refused and says so, the leaf rectangles
    /// run instead (taken in at least one case), and the outlier is reduced
    /// over an extension of the unwidened box; the kept targets alone widen
    /// at that bound (no outlier to count). The calls with the outlier, the
    /// refused as the widened, reduce as the closure does, so they keep the
    /// closure's masters. Of the candidate target sets
    /// on the two massive sunrises, those whose widening counted an outlier
    /// are tested (one must be).
    #[test]
    fn a_widening_that_would_crowd_out_the_outliers_extension_is_refused() {
        use crate::Integral;
        let options = |max_equations: usize| EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings: 2,
            max_equations,
            masters: true,
            per_sector: true,
            outlier_targets: 8,
            outlier_equations: 0,
            ..Default::default()
        };
        let number_after = |line: &str, prefix: &str| -> usize {
            let rest = &line[line.find(prefix).unwrap_or_else(|| panic!("{prefix:?} in {line}")) + prefix.len()..];
            rest.split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
        };
        let counted = "; the rank outliers' rectangles at its bounds ";
        let (mut tested, mut rectangles) = (0, 0);
        let mut seen = Vec::new();
        for (f, family) in [level_sunrise(), rank1_sunrise()].iter().enumerate() {
            for (c, (kept, outlier)) in OUTLIER_WIDENING_CANDIDATES.iter().enumerate() {
                let case = format!("f={f} c={c}");
                let kept: Vec<Integral> = kept.iter().map(|t| Integral(t.to_vec())).collect();
                let targets: Vec<Integral> = kept.iter().cloned().chain([Integral(outlier.to_vec())]).collect();
                let at = |k: i64| Rational::from((1, 3901 + 80 * f as i64 + 8 * c as i64 + k));
                let plain = targets_round(family, &targets, &at(0), options(3_000_000));
                if !plain.stages.iter().any(|s| s.contains(" are left out of the box, ")) {
                    seen.push(format!("{case}: no outlier"));
                    continue;
                }
                let Some(line) = plain.stages.iter().find(|s| s.starts_with("envelope widened from") && s.contains(counted)) else {
                    seen.push(format!("{case}: no widening counted an outlier: {:?}", plain.stages));
                    continue;
                };
                let alone = number_after(line, "the next box has ");
                let more = number_after(line, counted);
                let all = number_after(line, &format!("{counted}{more} more, "));
                assert!(more > 0 && all == alone + more, "{case}: {line}");
                let bound = all - 1;
                let gated = targets_round(family, &targets, &at(1), options(bound));
                let refused = format!(
                    "the next box has {alone} equations and the rank outliers' rectangles at its bounds {more} more, {all} in all, above max_equations = {bound}; "
                );
                assert!(
                    gated.stages.iter().any(|s| s.starts_with("envelope not widened from ") && s.contains(&refused)),
                    "{case}: {refused}: {:?}",
                    gated.stages
                );
                assert!(
                    !gated.stages.iter().any(|s| s.starts_with("envelope widened from") && s.contains(&format!("the next box has {alone} equations"))),
                    "{case}: {:?}",
                    gated.stages
                );
                assert!(
                    gated.stages.iter().any(|s| s.starts_with("envelope: 1 of 1 outliers reduced over an extension of the box by their rectangles (")),
                    "{case}: {:?}",
                    gated.stages
                );
                if gated.stages.iter().any(|s| s.starts_with("envelope widened by leaf rectangles from ")) {
                    rectangles += 1;
                }
                // The kept targets alone widen at that bound (no outlier to
                // count).
                let widened = envelope_round_options(family, &kept, &at(2), options(bound), false);
                assert!(
                    widened.stages.iter().any(|s| s.starts_with("envelope widened from")
                        && s.contains(&format!("the next box has {alone} equations"))
                        && !s.contains(counted)),
                    "{case}: {:?}",
                    widened.stages
                );
                tested += 1;
            }
        }
        assert!(tested > 0 && rectangles > 0, "tested {tested}, leaf rectangles taken {rectangles}: {seen:#?}");
    }

    /// E7.4: an outlier's rectangle holds the numerators of its sectors
    /// above the held rank up to its own within its own powers (at least
    /// one on each slot): on D0434's `[1 x 12, 0, -4, 0]` above rank 3, 4 of
    /// the 15 numerators of rank 4 in its sector, `(0, 4, 0)`, `(1, 3, 0)`,
    /// `(0, 3, 1)` and `(1, 2, 1)`; fewer than the whole rank's seeds (E6b's
    /// Option B) in its subsectors too, none held already, none in a sector
    /// not below it, and those of a routed sector's representative.
    #[test]
    fn an_outliers_rectangle_holds_fewer_seeds_than_its_whole_rank() {
        let mut top = [true; 15];
        top[12..].fill(false);
        let mut sub = top;
        sub[0] = false;
        let mut other = [false; 15];
        other[0] = true;
        other[12] = true;
        let mut outlier = [1i16; 15];
        outlier[12..].copy_from_slice(&[0, -4, 0]);
        let sectors = [top, sub, other];
        let seeded = [true, true, true];
        let held = [(0, 3), (0, 3), (0, 3)];
        let none = HashSet::new();
        let (rect, whole_rank) = rectangle_seeds(&sectors, &seeded, &held, &[outlier], None, 0, &none);
        assert!(!whole_rank);
        let in_top: Vec<[i16; 3]> = rect
            .iter()
            .filter(|s| s.map(|n| n > 0) == top)
            .map(|s| [s[12], s[13], s[14]])
            .collect();
        let mut sorted = in_top.clone();
        sorted.sort_unstable();
        assert_eq!(sorted, vec![[-1, -3, 0], [-1, -2, -1], [0, -4, 0], [0, -3, -1]]);
        // The subsector: its line 0 off, at most one numerator there.
        let in_sub: Vec<&[i16; 15]> = rect.iter().filter(|s| s.map(|n| n > 0) == sub).collect();
        assert!(in_sub.iter().all(|s| s[0] >= -1 && s[12] >= -1 && s[14] >= -1 && weight(s).2 == 4), "{in_sub:?}");
        // The whole rank-4 layer of a sector (Option B's seeds).
        let whole = |sector: usize| seeds(&sectors[sector..=sector], &[(0, 4)], Some(&[Some((0, 3))]), &[true]).len();
        assert!(in_sub.len() < whole(1), "{} of {}", in_sub.len(), whole(1));
        assert_eq!(whole(0), 15);
        assert_eq!(in_top.len(), 4);
        // Not below the outlier: none; unless it represents a routed sector
        // below it (here `sub`, routed onto `other`).
        assert!(!rect.iter().any(|s| s.map(|n| n > 0) == other));
        let route = |_: &[i16; 15], _: &IntegralOrder<15>| -> Option<Vec<([i16; 15], Coefficient)>> { None };
        let routes = Routes {
            representative: HashMap::from([(sub, other)]),
            route: &route,
            identity: [0; 32],
        };
        let (routed, _) = rectangle_seeds(&sectors, &[true, false, true], &held, &[outlier], Some(&routes), 0, &none);
        assert!(routed.iter().any(|s| s.map(|n| n > 0) == other));
        assert!(!routed.iter().any(|s| s.map(|n| n > 0) == sub));
        // Held already: left out.
        let mut held_seed = [1i16; 15];
        held_seed[12..].copy_from_slice(&sorted[0]);
        let have: HashSet<&[i16; 15]> = [&held_seed].into_iter().collect();
        let (fewer, _) = rectangle_seeds(&sectors, &seeded, &held, &[outlier], None, 0, &have);
        assert_eq!(fewer.len() + 1, rect.len());
        // A sector held at the outlier's rank takes none.
        let (at_rank, _) = rectangle_seeds(&sectors, &seeded, &[(0, 4), (0, 3), (0, 3)], &[outlier], None, 0, &none);
        assert!(!at_rank.iter().any(|s| s.map(|n| n > 0) == top));
        // Widened by a slot: (2, 5, 2) holds 9 of the 15; by three, every
        // slot holds the rank: the whole layer, Option B's.
        let in_top_of = |seeds: &[[i16; 15]]| seeds.iter().filter(|s| s.map(|n| n > 0) == top).count();
        let (once, whole_once) = rectangle_seeds(&sectors, &seeded, &held, &[outlier], None, 1, &none);
        assert_eq!((in_top_of(&once), whole_once), (9, false));
        let (thrice, whole_thrice) = rectangle_seeds(&sectors, &seeded, &held, &[outlier], None, 3, &none);
        assert_eq!((in_top_of(&thrice), whole_thrice), (15, true));
        assert_eq!(thrice.iter().filter(|s| s.map(|n| n > 0) == sub).count(), whole(1));
    }

    #[test]
    fn a_dotted_outliers_rectangle_seeds_its_missing_dot_layers() {
        let top = [true, true, true, false, false];
        let sub = [true, true, false, false, false];
        let sectors = [top, sub];
        let seeded = [true, true];
        // Kept box holds dots <= 0, rank <= 2 in top and dots <= 1, rank <= 2 in sub.
        let held = [(0, 2), (1, 2)];
        // Outlier in top has dots = 1, rank = 3: exceeds top's held dots (0) and rank (2).
        let outlier = [2i16, 1, 1, -2, -1];
        let none = HashSet::new();
        let (rect, whole_rank) = rectangle_seeds(&sectors, &seeded, &held, &[outlier], None, 0, &none);
        assert!(!whole_rank);
        // The outlier itself (dots=1, rank=3) must be seeded in top.
        assert!(rect.contains(&outlier), "dotted outlier missing from its own rectangle: {rect:?}");
        // Also includes missing dots=1 layer at rank <= 2 in top (e.g. [2, 1, 1, 0, 0]).
        assert!(rect.contains(&[2, 1, 1, 0, 0]));
        // Subsector already held dots=1, so only rank=3 seeds appear there.
        let in_sub: Vec<&[i16; 5]> = rect.iter().filter(|s| s.map(|n| n > 0) == sub).collect();
        assert!(!in_sub.is_empty());
        assert!(in_sub.iter().all(|s| weight(s).2 == 3 && weight(s).1 <= 1));
    }

    /// Review D5 H-1: an envelope that declines (every box above
    /// `max_equations: 1`) leaves the whole problem to the level loop, which
    /// then runs exactly as without an envelope: the same bank passes, rules
    /// applied, banks built and parallel sector searches, and the same
    /// reductions, even when every batch crosses the parallel threshold
    /// (`rows = 1`), where a bounded envelope's leftovers skip the bank.
    #[test]
    fn a_declined_envelope_skips_no_parametric_search() {
        use crate::Integral;
        let targets = [
            Integral(vec![2, 2, 1, 0, 0]),
            Integral(vec![1, 1, 1, -2, 0]),
            Integral(vec![2, 1, 1, -1, -1]),
        ];
        let declined = EnvelopeOptions {
            dots: 0,
            rank: 0,
            max_equations: 1,
            ..Default::default()
        };
        for workers in [1, 4] {
            for rows in [0, 1, 64] {
                let (plain, without) = level_passes(rows, workers, None, &targets);
                let (reduction, passes) = level_passes(rows, workers, Some(declined.clone()), &targets);
                assert_eq!((without.declined, passes.declined), (0, 1), "workers={workers}, rows={rows}");
                let sorted = |rows: &[usize]| {
                    let mut rows = rows.to_vec();
                    rows.sort_unstable();
                    rows
                };
                assert_eq!(
                    (
                        passes.parametric,
                        passes.applied,
                        passes.prepared_sectors,
                        &passes.banks_built,
                        sorted(&passes.parallel_rows)
                    ),
                    (
                        without.parametric,
                        without.applied,
                        without.prepared_sectors,
                        &without.banks_built,
                        sorted(&without.parallel_rows)
                    ),
                    "a declined envelope must leave the level loop as without one (workers={workers}, rows={rows})"
                );
                assert!(passes.parametric > 0, "workers={workers}, rows={rows}: {passes:?}");
                for target in &targets {
                    let (a, b) = (reduction.expand(target).unwrap(), plain.expand(target).unwrap());
                    assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
                    for (master, c) in &a {
                        assert!((c - &b[master]).together().cancel().is_zero(), "{target:?} -> {master:?}");
                    }
                }
            }
        }
    }


    /// The equal-mass `l`-loop vacuum banana ([`level_banana`] at five loops
    /// with mass term `mass`; each mass is another family, whose kept boxes
    /// are its own): lines `k_1 .. k_l` and `k_1 + ... + k_l`, and the
    /// irreducible numerators `k_i.k_j` (`i < j`) but the last.
    fn banana_family(l: usize, mass: i64) -> crate::IntegralFamily {
        let line = |loops: Vec<i64>, mass: Atom| crate::Propagator::quadratic(&loops, &[], mass, &[]).unwrap();
        let mut propagators: Vec<_> = (0..l)
            .map(|i| line((0..l).map(|j| i64::from(i == j)).collect(), Atom::num(mass)))
            .collect();
        propagators.push(line(vec![1; l], Atom::num(mass)));
        for (i, j) in (0..l).flat_map(|i| (i + 1..l).map(move |j| (i, j))) {
            if (i, j) != (l - 2, l - 1) {
                propagators.push(line((0..l).map(|k| i64::from(k == i || k == j)).collect(), Atom::new()));
            }
        }
        crate::IntegralFamily {
            name: format!("envelope_banana_{l}_{}", -mass),
            loops: (1..=l).map(|i| format!("k{i}")).collect(),
            external: vec![],
            external_gram: vec![],
            propagators,
            physical_propagators: l + 1,
            epsilon: symbol!("envelope_sector::banana_eps"),
            dimension: 2,
        }
    }

    fn banana_integral(l: usize, powers: &[i16]) -> crate::Integral {
        let mut powers = powers.to_vec();
        powers.resize(l * (l + 1) / 2, 0);
        crate::Integral(powers)
    }

    /// One reduction call through the envelope: its envelope stages, the
    /// boxes it offered to keep (without the rank-first states kept beside
    /// them, which it counts) and its reduction.
    struct Round {
        stages: Vec<String>,
        stored: Vec<kept::Stored>,
        #[allow(dead_code)]
        rank_first_stored: usize,
        reduction: crate::reduction::Reduction,
    }

    impl Round {
        /// The last envelope call's summary.
        fn summary(&self) -> &str {
            self.stages.iter().rfind(|s| s.starts_with("envelope dots")).map_or("", String::as_str)
        }

        fn of(&self, target: &crate::Integral) -> BTreeMap<crate::Integral, Atom> {
            self.reduction.expand(target).unwrap().into_iter().collect()
        }

        /// Its leaves of `targets` are scalar integrals.
        fn scalar(&self, targets: &[crate::Integral]) -> bool {
            targets.iter().all(|t| self.of(t).keys().all(|leaf| leaf.0.iter().all(|&n| n >= 0)))
        }

        /// Its leaves of `targets`, each one dot up on its first line: the
        /// next derivative round's targets.
        fn derivatives(&self, targets: &[crate::Integral]) -> Vec<crate::Integral> {
            let mut next = BTreeSet::new();
            for target in targets {
                for mut leaf in self.of(target).into_keys() {
                    let first = leaf.0.iter().position(|&n| n > 0).expect("a leaf has a line");
                    leaf.0[first] += 1;
                    next.insert(leaf);
                }
            }
            next.into_iter().collect()
        }

        /// It stayed a scalar box throughout, whether it extended a box an
        /// earlier call kept or (another test's calls having pushed that box
        /// out of the process-wide store) started afresh: no numerator bound,
        /// no rank-1 seed kept. `tests/native_envelope.rs` checks the
        /// extension itself.
        fn assert_stays_scalar(&self) {
            assert!(
                self.stages.iter().filter(|s| s.starts_with("envelope dots")).all(|s| s.contains(", rank <= 0 ")),
                "{:?}",
                self.stages
            );
            assert!(!self.stages.iter().any(|s| s.contains("rank <= 1")), "{:?}", self.stages);
            self.assert_keeps_scalar_boxes();
        }

        fn assert_keeps_scalar_boxes(&self) {
            assert!(!self.stored.is_empty(), "{:?}", self.stages);
            assert!(self.stored.iter().all(|b| b.seed_rank == 0 && b.held_rank == 0), "{:?}", self.stored);
        }
    }

    fn assert_same(a: &BTreeMap<crate::Integral, Atom>, b: &BTreeMap<crate::Integral, Atom>, target: &crate::Integral) {
        assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>(), "{target:?}");
        for (leaf, c) in a {
            assert!((c - &b[leaf]).together().cancel().is_zero(), "{target:?} -> {leaf:?}");
        }
    }

    /// A `per_sector` `masters` envelope call over `family` with `dots`
    /// (`rank: 0`, `widenings: 2`, as production runs) requesting
    /// `requested`.
    fn envelope_round(family: &crate::IntegralFamily, requested: &[crate::Integral], dots: u8) -> Round {
        envelope_round_at(family, requested, dots, &Rational::from((1, 10)))
    }

    /// [`envelope_round`] at `epsilon` (another family for the kept boxes).
    fn envelope_round_at(
        family: &crate::IntegralFamily,
        requested: &[crate::Integral],
        dots: u8,
        epsilon: &Rational,
    ) -> Round {
        envelope_round_with(family, requested, dots, epsilon, true, false)
    }

    /// [`envelope_round_at`], with `masters` or without, and with symmetry
    /// rules (a symmetry-routed box) if `symmetry_rules`.
    fn envelope_round_with(
        family: &crate::IntegralFamily,
        requested: &[crate::Integral],
        dots: u8,
        epsilon: &Rational,
        masters: bool,
        symmetry_rules: bool,
    ) -> Round {
        let options = EnvelopeOptions {
            dots,
            rank: 0,
            widenings: 2,
            max_equations: 3_000_000,
            masters,
            per_sector: true,
            ..Default::default()
        };
        envelope_round_options(family, requested, epsilon, options, symmetry_rules)
    }

    /// [`envelope_round_with`] with the envelope's options given whole.
    fn envelope_round_options(
        family: &crate::IntegralFamily,
        requested: &[crate::Integral],
        epsilon: &Rational,
        options: EnvelopeOptions,
        symmetry_rules: bool,
    ) -> Round {
        use crate::reduction::ReductionBackend as _;
        let stages = Arc::new(Mutex::new(Vec::new()));
        let record = Arc::clone(&stages);
        let context = crate::RunContext {
            progress: Some(Arc::new(move |event| {
                if let crate::Progress::Stage { name } = event
                    && name.starts_with("envelope")
                {
                    record.lock().unwrap().push(name);
                }
            })),
            ..Default::default()
        };
        let backend = crate::RustRedBackend {
            envelope: Some(options),
            symmetry_rules,
            ..Default::default()
        };
        kept::STORED.with_borrow_mut(Vec::clear);
        let reduction = backend.reduce_at_epsilon(family, requested, epsilon, &context).unwrap();
        let (rank_first, stored): (Vec<kept::Stored>, Vec<kept::Stored>) = kept::STORED.take().into_iter().partition(|s| s.rank_first);
        let stages = stages.lock().unwrap().clone();
        Round {
            stages,
            stored,
            rank_first_stored: rank_first.len(),
            reduction,
        }
    }

    /// `envelope_round` over `targets` and the closure's leaves of them,
    /// whose reductions of `targets` must equal the closure's composed with
    /// its reductions of the closure's leaves.
    fn rank1_round(family: &crate::IntegralFamily, targets: &[crate::Integral], dots: u8) -> Round {
        rank1_round_at(family, targets, dots, &Rational::from((1, 10)))
    }

    /// [`rank1_round`] at `epsilon`.
    fn rank1_round_at(
        family: &crate::IntegralFamily,
        targets: &[crate::Integral],
        dots: u8,
        epsilon: &Rational,
    ) -> Round {
        rank1_round_with(family, targets, dots, epsilon, false)
    }

    /// [`rank1_round_at`], with symmetry rules if `symmetry_rules`.
    fn rank1_round_with(
        family: &crate::IntegralFamily,
        targets: &[crate::Integral],
        dots: u8,
        epsilon: &Rational,
        symmetry_rules: bool,
    ) -> Round {
        use crate::reduction::ReductionBackend as _;
        let closure = crate::RustRedBackend::default()
            .reduce_at_epsilon(family, targets, epsilon, &crate::RunContext::default())
            .unwrap();
        let mut requested = targets.to_vec();
        for target in targets {
            for leaf in closure.expand(target).unwrap().into_keys() {
                if !requested.contains(&leaf) {
                    requested.push(leaf);
                }
            }
        }
        let round = envelope_round_with(family, &requested, dots, epsilon, true, symmetry_rules);
        assert_reduces_like(&closure, &round.reduction, targets);
        round
    }

    /// The massive two-loop sunrise whose `[3, 1, 1, 0, 0]` only the rank-1
    /// check reduces (the dot check alone keeps it as a master).
    fn rank1_sunrise() -> crate::IntegralFamily {
        let mut sunrise = level_sunrise();
        let gram = vec![vec![Atom::num(7)]];
        sunrise.propagators[0] = crate::Propagator::quadratic(&[1, 0], &[0], Atom::num(5), &gram).unwrap();
        sunrise
    }

    /// D5b, taken: the `per_sector` `masters` check's rank-1 seeds (D4b),
    /// eliminated on a copy of the box, reach no leaf outside it, so the
    /// copy's reduction is taken, exactly as the closure reduces. On the
    /// massive two-loop sunrise it reduces `[3, 1, 1, 0, 0]`, which the dot
    /// check alone (`kept::CAP` 0: no copy) keeps as a master, onto the
    /// sunrise's masters; on the three-loop banana it reduces as the dot
    /// check alone. Either way the box kept for later calls holds no rank-1
    /// seed and no numerator bound, and the derivative round stays a scalar
    /// box with scalar leaves.
    #[test]
    fn rank1_masters_checks_keep_scalar_boxes_for_later_rounds() {
        // D5b's copy in the solvers' order (E1 adds the rank-first order).
        RANK1_ORDER.set(Some(Rank1Order::Standard));
        let sunrise = rank1_sunrise();
        let fake = crate::Integral(vec![3, 1, 1, 0, 0]);
        let cases = [
            (sunrise, vec![crate::Integral(vec![2, 2, 1, 0, 0]), fake.clone()], Some(fake)),
            (
                banana_family(3, -2),
                vec![banana_integral(3, &[2, 2, 1, 1]), banana_integral(3, &[2, 2, 1, 0])],
                None,
            ),
        ];
        for (family, first, reduced) in cases {
            // The dot check alone keeps a master the closure reduces
            // (the sunrise's), so its leaves need not be the closure's.
            kept::CAP.set(Some(0));
            let alone = envelope_round(&family, &first, 0);
            kept::CAP.set(None);
            assert!(alone.summary().contains("rank-1 check skipped: the box holds"), "{}", alone.summary());
            let round = rank1_round(&family, &first, 0);
            round.assert_keeps_scalar_boxes();
            assert!(round.stages.iter().any(|s| s.contains("(+ rank-1 check in")), "{:?}", round.stages);
            let summary = round.summary();
            assert!(summary.contains("rank-1 check: ") && summary.contains(", taken"), "{summary}");
            assert!(summary.contains(" MB copied in "), "{summary}");
            for target in &first {
                assert!(!round.of(target).contains_key(target), "{target:?}: {:?}", round.of(target));
                match &reduced {
                    Some(fake) => {
                        assert!(alone.of(target).contains_key(fake), "{target:?}: {:?}", alone.of(target));
                        assert!(!round.of(target).contains_key(fake), "{target:?}: {:?}", round.of(target));
                    }
                    None => assert_same(&alone.of(target), &round.of(target), target),
                }
            }
            assert!(round.scalar(&first));
            // The derivative round: the leaves one dot up, and the targets
            // one dot up (which raise its box to the one kept).
            let mut second = round.derivatives(&first);
            second.extend(first.iter().map(|target| {
                let mut up = target.clone();
                up.0[0] += 1;
                up
            }));
            let later = rank1_round(&family, &second, 0);
            later.assert_stays_scalar();
            assert!(later.scalar(&second));
        }
    }

    /// D5b, not taken: on the five-loop banana (`dots: 0`, as production)
    /// the rank-1 check reduces `[2, 2, 1, 1, 1, 1]` onto the unreduced
    /// rank-1 integral `[1, 1, 1, 1, 1, 1, -1, 0, ...]`, which the order puts
    /// below it and which lies outside the box: a change of basis, not a
    /// reduction. The dot check stands: the call reduces exactly as the dot
    /// check alone (a box above the kept-box bound is not copied:
    /// `kept::CAP` 0), keeps `[2, 2, 1, 1, 1, 1]` as a master and keeps a
    /// scalar box, and the derivative round (the leaves one dot up, alone,
    /// as a fit requests them) stays a rank-0 box.
    #[test]
    fn rank1_masters_checks_reaching_rank1_leaves_or_too_large_keep_the_dot_check() {
        // D5b's copy in the solvers' order (E1 adds the rank-first order).
        RANK1_ORDER.set(Some(Rank1Order::Standard));
        let family = banana_family(5, -3);
        let first = [banana_integral(5, &[2, 2, 1, 1, 1, 1]), banana_integral(5, &[2, 2, 1, 1, 1, 0])];
        kept::CAP.set(Some(0));
        let alone = rank1_round(&family, &first, 0);
        kept::CAP.set(None);
        assert!(alone.summary().contains("rank-1 check skipped: the box holds"), "{}", alone.summary());
        let round = rank1_round(&family, &first, 0);
        round.assert_keeps_scalar_boxes();
        for target in &first {
            assert_same(&alone.of(target), &round.of(target), target);
        }
        assert!(round.of(&first[0]).contains_key(&first[0]), "{:?}", round.of(&first[0]));
        assert!(
            round.summary().contains(
                "not taken: it reaches 1 leaves outside the box the dot check does not, e.g. [1, 1, 1, 1, 1, 1, -1, 0"
            ),
            "{}",
            round.summary()
        );
        assert!(round.stages.iter().any(|s| s.starts_with("envelope: rank-1 check: ")), "{:?}", round.stages);
        assert!(round.scalar(&first));
        let second = round.derivatives(&first);
        let later = envelope_round(&family, &second, 0);
        later.assert_stays_scalar();
        assert!(later.scalar(&second));
    }

    /// Review D5 L-2 and L-7: a rank-1 check's copy that declines (its
    /// extension, or the formation or exact replay of a taken copy) leaves
    /// the dot check standing: the call says why, keeps its scalar box for
    /// later calls instead of declining the whole envelope, and reduces onto
    /// the dot check's leaves, which keep the sunrise's `[3, 1, 1, 0, 0]`
    /// that the taken copy reduces. Each run is at its own epsilon, so no
    /// call meets another's kept box (a kept box changes which leaves a
    /// later call of the same reduction keeps, so the reference is the
    /// declined extension, which is the dot check as it runs in a fit, not
    /// `kept::CAP` 0).
    #[test]
    fn a_declined_rank1_copy_leaves_the_dot_check_standing() {
        // D5b's copy in the solvers' order (E1 adds the rank-first order).
        RANK1_ORDER.set(Some(Rank1Order::Standard));
        let sunrise = rank1_sunrise();
        let fake = crate::Integral(vec![3, 1, 1, 0, 0]);
        let first = [crate::Integral(vec![2, 2, 1, 0, 0]), fake.clone()];
        let leaves = |round: &Round| -> Vec<BTreeSet<crate::Integral>> {
            first.iter().map(|target| round.of(target).into_keys().collect()).collect()
        };
        let taken = rank1_round_at(&sunrise, &first, 0, &Rational::from((1, 13)));
        assert!(taken.summary().contains(", taken"), "{}", taken.summary());
        assert!(!taken.of(&fake).contains_key(&fake), "{:?}", taken.of(&fake));
        let faults = [
            (Rank1Fault::Extend, 3, "rank-1 check declined (a test fault); the dot check stands"),
            (Rank1Fault::Formation, 7, ", taken, but its formation declined (a test fault); the dot check stands"),
            (Rank1Fault::Exact, 9, ", taken, but its exact replay declined (a test fault); the dot check stands"),
        ];
        let mut reference = None;
        for (fault, denominator, note) in faults {
            RANK1_FAULT.set(Some(fault));
            // The dot check alone keeps the fake as a master beside the
            // sunrise's, so the closure's leaves do not compose to it.
            let round = envelope_round_at(&sunrise, &first, 0, &Rational::from((1, denominator)));
            RANK1_FAULT.set(None);
            assert!(round.summary().contains(note), "{fault:?}: {}", round.summary());
            round.assert_keeps_scalar_boxes();
            assert!(round.of(&fake).contains_key(&fake), "{fault:?}: {:?}", round.stages);
            let reference = reference.get_or_insert_with(|| leaves(&round));
            assert_eq!(&leaves(&round), reference, "{fault:?}: {:?}", round.stages);
        }
    }

    /// E1: the `masters` check's rank-first elimination (every integral with
    /// a numerator harder than every scalar one) reduces the scalar targets
    /// through scalar pivots and routes only, onto scalar leaves, with
    /// scalar rules that descend in the solvers' order, and keeps the scalar
    /// box. On the massive sunrise it reduces `[3, 1, 1, 0, 0]` as the
    /// standard copy does, but the standard copy's rules run through rank-1
    /// integrals and the rank-first ones do not; on the four-loop banana,
    /// whose standard copy swaps the master `[2, 2, 1, 1, 1]` onto
    /// `[1, 1, 1, 1, 1, -1, ...]` and is not taken, the rank-first
    /// elimination after it (`Fallback`) or alone (`RankFirst`) is taken, with
    /// the closure's leaves.
    #[test]
    fn rank_first_checks_reduce_with_scalar_pivots_rules_and_boxes() {
        let run = |order: Rank1Order, family: &crate::IntegralFamily, targets: &[crate::Integral], denominator: i64| {
            RANK1_ORDER.set(Some(order));
            RULES.with_borrow_mut(Vec::clear);
            RANK_FIRST_AUDIT.set([0; 5]);
            let round = rank1_round_at(family, targets, 0, &Rational::from((1, denominator)));
            RANK1_ORDER.set(None);
            round.assert_keeps_scalar_boxes();
            (round, RULES.take(), RANK_FIRST_AUDIT.get())
        };
        let numerator = |p: &Vec<i16>| p.iter().any(|&n| n < 0);
        let sunrise = rank1_sunrise();
        let fake = crate::Integral(vec![3, 1, 1, 0, 0]);
        let first = vec![crate::Integral(vec![2, 2, 1, 0, 0]), fake.clone()];
        let (standard, rules, audit) = run(Rank1Order::Standard, &sunrise, &first, 37);
        assert!(standard.summary().contains("on a copy of the box (") && standard.summary().contains(", taken"), "{}", standard.summary());
        assert_eq!(audit, [0; 5]);
        assert!(rules.iter().any(|(t, rhs, _)| numerator(t) || rhs.iter().any(numerator)), "{rules:?}");
        let banana = banana_family(4, -3);
        let targets = vec![
            banana_integral(4, &[2, 2, 1, 1, 1]),
            banana_integral(4, &[2, 2, 1, 1, 0]),
            banana_integral(4, &[3, 1, 1, 1, 1]),
        ];
        let cases = [
            (Rank1Order::RankFirst, &sunrise, &first, 41, "rank-1 check: 74 seeds; rank-first: "),
            (Rank1Order::Fallback, &banana, &targets, 43, "not taken: 8 leaves the dot check does not reach would go to a sector search, e.g. [1, 1, 1, 1, 1, -1, 0, 0, 0, 0]; rank-first: "),
            (Rank1Order::RankFirst, &banana, &targets, 47, "rank-1 check: 555 seeds; rank-first: "),
        ];
        for (order, family, targets, denominator, note) in cases {
            let (round, rules, audit) = run(order, family, targets, denominator);
            let summary = round.summary();
            assert!(summary.contains(note) && summary.contains("), taken"), "{order:?}: {summary}");
            assert!(audit[0] >= 1, "{order:?}: {audit:?}");
            assert_eq!(audit[1..4], [0; 3], "{order:?}: scalar pivots with a numerator, structural numerators, routes");
            assert!(!rules.is_empty());
            for (target, rhs, descends) in &rules {
                assert!(!numerator(target) && !rhs.iter().any(numerator), "{order:?}: {target:?} -> {rhs:?}");
                assert!(descends, "{order:?}: {target:?} -> {rhs:?}");
            }
            assert!(round.scalar(targets), "{order:?}");
        }
        let (round, _, _) = run(Rank1Order::RankFirst, &sunrise, &first, 53);
        assert!(!round.of(&fake).contains_key(&fake), "{:?}", round.of(&fake));
    }

    /// E1 and Review D5 L-2: a rank-first elimination that declines (its
    /// extension, or the formation or exact replay of a taken one) or that
    /// reaches a leaf beyond the box the dot check does not (`Escape`, so not
    /// taken) leaves the dot check standing, as the standard copy does: the
    /// call says why, keeps its scalar box and keeps the sunrise's
    /// `[3, 1, 1, 0, 0]`.
    #[test]
    fn a_declined_rank_first_check_leaves_the_dot_check_standing() {
        let sunrise = rank1_sunrise();
        let fake = crate::Integral(vec![3, 1, 1, 0, 0]);
        let first = [crate::Integral(vec![2, 2, 1, 0, 0]), fake.clone()];
        let faults = [
            (Rank1Fault::Extend, 59, "; rank-first elimination declined (a test fault); the dot check stands"),
            (Rank1Fault::Formation, 61, "), taken, but its formation declined (a test fault); the dot check stands"),
            (Rank1Fault::Exact, 67, "), taken, but its exact replay declined (a test fault); the dot check stands"),
            (Rank1Fault::Escape, 71, ", not taken: 1 leaves the dot check does not reach would go to a sector search, e.g. [6"),
            // Review E1 M2: a new leaf on the box's dots face, and one inside
            // the box that was no leaf before the check, would go to a
            // sector search as well.
            (Rank1Fault::EscapeFace, 73, ", not taken: 1 leaves the dot check does not reach would go to a sector search, e.g. ["),
            (Rank1Fault::EscapeUnchecked, 79, ", not taken: 1 leaves the dot check does not reach would go to a sector search, e.g. ["),
        ];
        let mut reference = None;
        for (fault, denominator, note) in faults {
            RANK1_ORDER.set(Some(Rank1Order::RankFirst));
            RANK1_FAULT.set(Some(fault));
            let round = envelope_round_at(&sunrise, &first, 0, &Rational::from((1, denominator)));
            RANK1_FAULT.set(None);
            RANK1_ORDER.set(None);
            assert!(round.summary().contains(note), "{fault:?}: {}", round.summary());
            round.assert_keeps_scalar_boxes();
            assert!(round.of(&fake).contains_key(&fake), "{fault:?}: {:?}", round.stages);
            let leaves: Vec<BTreeSet<crate::Integral>> = first.iter().map(|t| round.of(t).into_keys().collect()).collect();
            assert_eq!(&leaves, reference.get_or_insert_with(|| leaves.clone()), "{fault:?}");
        }
    }

    /// E9a (Fix F): a rank-1 copy or rank-first elimination whose exact
    /// replay declined on its price leaves no dot check box of at least its
    /// leaves and weighed formation work to try: that box would decline
    /// alike, so the envelope declines at once and the closure reduces the
    /// targets (D0434's 106-leaf dot check box, E8a, spent 294 s more on a
    /// probe and an exact replay before it declined too). A dot check box
    /// of less formation work than the declined copy's still stands, and
    /// so does one after a decline not on its price (above).
    #[test]
    fn a_rank_first_box_declined_on_its_price_skips_the_dot_check_box_it_dominates() {
        let sunrise = rank1_sunrise();
        let fake = crate::Integral(vec![3, 1, 1, 0, 0]);
        let first = [crate::Integral(vec![2, 2, 1, 0, 0]), fake.clone()];
        for (order, denominator) in [(Rank1Order::RankFirst, 101), (Rank1Order::Standard, 103)] {
            RANK1_ORDER.set(Some(order));
            RANK1_FAULT.set(Some(Rank1Fault::ExactPriced));
            let skipped = envelope_round_at(&sunrise, &first, 0, &Rational::from((1, denominator)));
            RANK1_FAULT.set(Some(Rank1Fault::ExactPricedHeavy));
            let stands = envelope_round_at(&sunrise, &first, 0, &Rational::from((1, denominator + 6)));
            RANK1_FAULT.set(None);
            RANK1_ORDER.set(None);
            let line = skipped
                .stages
                .iter()
                .find(|s| s.starts_with("envelope: the dot check's box ("))
                .unwrap_or_else(|| panic!("{order:?}: {:?}", skipped.stages));
            assert!(
                line.contains("M formation work weighed by its depths) is not tried: the rank-first box it would stand for (")
                    && line.ends_with(" M) declined on its price"),
                "{line}"
            );
            assert!(
                skipped.stages.iter().any(|s| s.starts_with("envelope declined, the closure reduces the targets:")
                    && s.contains("a test fault; the dot check's box of ")
                    && s.contains(" weighed formation work would decline alike")),
                "{order:?}: {:?}",
                skipped.stages
            );
            assert!(
                skipped.stages.iter().any(|s| s.ends_with("declined (a test fault); the dot check stands where its box is lighter")),
                "{order:?}: {:?}",
                skipped.stages
            );
            // The closure reduces the targets.
            use crate::reduction::ReductionBackend as _;
            let closure = crate::RustRedBackend::default()
                .reduce_at_epsilon(&sunrise, &first, &Rational::from((1, denominator)), &crate::RunContext::default())
                .unwrap();
            for target in &first {
                let expected: BTreeMap<crate::Integral, Atom> = closure.expand(target).unwrap().into_iter().collect();
                assert_eq!(skipped.of(target), expected, "{order:?}: {target:?}");
            }
            let note = "taken, but its exact replay declined (a test fault); the dot check stands";
            assert!(stands.summary().contains(note), "{order:?}: {}", stands.summary());
            assert!(!stands.stages.iter().any(|s| s.contains("is not tried")), "{order:?}: {:?}", stands.stages);
            stands.assert_keeps_scalar_boxes();
            assert!(stands.of(&fake).contains_key(&fake), "{order:?}: {:?}", stands.stages);
        }
    }

    /// Review E1 M2: [`settled`] keeps a leaf as a master only inside its
    /// sector's bounds, off the dots and rank faces, in a seeded sector and,
    /// with a check's record, a leaf before the check. Each clause decides
    /// on its own: dropping any one of them changes an assertion.
    #[test]
    fn settled_leaves_are_inside_off_the_faces_seeded_and_checked() {
        // Dots 1, rank 1.
        let leaf = [2, 1, 0, -1];
        let checked: HashSet<[i16; 4]> = [[1, 1, 0, 0], leaf, [1, 1, 1, 0]].into();
        assert!(settled(&leaf, (2, 2), false, None));
        assert!(settled(&leaf, (2, 2), false, Some(&checked)));
        // A routed sector's leaf has no route: the level loop searches it.
        assert!(!settled(&leaf, (2, 2), true, None));
        // Beyond the dots or rank bound (with no face at a zero bound).
        assert!(!settled(&leaf, (0, 2), false, None));
        assert!(!settled(&leaf, (2, 0), false, None));
        // On the dots or rank face.
        assert!(!settled(&leaf, (1, 2), false, None));
        assert!(!settled(&leaf, (2, 1), false, None));
        // A zero bound has no face: no dots within dots <= 0, no numerator
        // within rank <= 0.
        assert!(settled(&[1, 1, 0, 0], (0, 0), false, None));
        assert!(settled(&[1, 1, 0, 0], (0, 0), false, Some(&checked)));
        // Not a leaf before the check.
        let unchecked = [1, 2, 0, -1];
        assert!(settled(&unchecked, (2, 2), false, None));
        assert!(!settled(&unchecked, (2, 2), false, Some(&checked)));
    }

    /// Review E1 M2: a rank-first reduction that is taken keeps as masters
    /// the leaves it checked itself (its own leaves before its dot seeds),
    /// also one the dot check's record lacks (`Rank1Fault::Checked` drops
    /// one from it, as when the two orders' leaves before the check differ):
    /// the call keeps as many masters without a sector search, and reduces
    /// alike.
    #[test]
    fn a_taken_rank_first_check_keeps_the_masters_it_checked_itself() {
        let sunrise = rank1_sunrise();
        let first = [crate::Integral(vec![2, 2, 1, 0, 0]), crate::Integral(vec![3, 1, 1, 0, 0])];
        let run = |fault: Option<Rank1Fault>, denominator: i64| {
            RANK1_ORDER.set(Some(Rank1Order::RankFirst));
            RANK1_FAULT.set(fault);
            let round = envelope_round_at(&sunrise, &first, 0, &Rational::from((1, denominator)));
            RANK1_FAULT.set(None);
            RANK1_ORDER.set(None);
            assert!(round.summary().contains("), taken"), "{fault:?}: {}", round.summary());
            let kept = round.stages.iter().find_map(|s| {
                let (count, _) = s.strip_prefix("envelope: ")?.split_once(" leaves inside its box kept as masters")?;
                count.parse::<usize>().ok()
            });
            (round, kept)
        };
        let (plain, kept) = run(None, 83);
        assert!(kept.is_some_and(|n| n > 0), "{:?}", plain.stages);
        let (forgotten, forgotten_kept) = run(Some(Rank1Fault::Checked), 89);
        assert!(forgotten.summary().contains("the dot check's record forgets"), "{}", forgotten.summary());
        assert_eq!(forgotten_kept, kept, "{:?}", forgotten.stages);
        // At its own epsilon each: the same leaves.
        for target in &first {
            assert_eq!(plain.of(target).into_keys().collect::<Vec<_>>(), forgotten.of(target).into_keys().collect::<Vec<_>>(), "{target:?}");
        }
    }

    /// Review E1 M3: a rank-first check on a symmetry-routed box (the
    /// five-loop banana with symmetry rules). The rank-first state routes
    /// its routed sectors' integrals itself (`IncrementalEnvelope::route` in
    /// the rank-first order), every route it holds is scalar, its rules are
    /// scalar and descend in the solvers' order, and it reduces as the
    /// closure. A new leaf in a routed sector (`Rank1Fault::EscapeRouted`)
    /// would go to a sector search: the rank-first reduction is then not
    /// taken and the dot check stands. For `[2, 2, 1, 1, 1, 1]` and
    /// `[2, 2, 1, 1, 1, 0]` the check is taken and emits rules (the dotted
    /// masters `[2, 2, 1, 1, 1, 1]` and `[3, 1, 1, 1, 1, 1]` alone emit none,
    /// and sets with `[3, 2, 1, 1, 1, 1]` take minutes in the dev profile).
    #[test]
    fn rank_first_checks_route_symmetric_sectors_in_their_own_order() {
        let numerator = |p: &Vec<i16>| p.iter().any(|&n| n < 0);
        let banana = banana_family(5, -1);
        // A dotted target set whose closure the dev profile reduces in
        // seconds (sets with a target of three dots on a line take minutes).
        let targets: Vec<crate::Integral> =
            [&[2, 2, 1, 1, 1, 1][..], &[2, 2, 1, 1, 1, 0]].iter().map(|t| banana_integral(5, t)).collect();
        RANK1_ORDER.set(Some(Rank1Order::RankFirst));
        RULES.with_borrow_mut(Vec::clear);
        RANK_FIRST_AUDIT.set([0; 5]);
        let round = rank1_round_with(&banana, &targets, 0, &Rational::from((1, 105)), true);
        let (rules, audit) = (RULES.take(), RANK_FIRST_AUDIT.get());
        RANK1_ORDER.set(None);
        let summary = round.summary();
        assert!(summary.contains("; symmetry-routed: ") && summary.contains("rank-1 check: "), "{summary}");
        assert!(summary.contains("), taken") && !rules.is_empty(), "{summary}");
        assert!(summary.contains("; the rank-first state: "), "{summary}");
        assert!(audit[0] >= 1 && audit[4] > 0, "rank-first states and their route rows: {audit:?}");
        assert_eq!(audit[1..4], [0; 3], "scalar pivots with a numerator, structural numerators, routes: {audit:?}");
        for (target, rhs, descends) in &rules {
            assert!(!numerator(target) && !rhs.iter().any(numerator), "{target:?} -> {rhs:?}");
            assert!(descends, "{target:?} -> {rhs:?}");
        }
        assert!(round.scalar(&targets));
        round.assert_keeps_scalar_boxes();
        // A new routed leaf: not taken, the dot check stands.
        RANK1_ORDER.set(Some(Rank1Order::RankFirst));
        RANK1_FAULT.set(Some(Rank1Fault::EscapeRouted));
        let escaped = rank1_round_with(&banana, &targets, 0, &Rational::from((1, 109)), true);
        RANK1_FAULT.set(None);
        RANK1_ORDER.set(None);
        assert!(
            escaped.summary().contains(", not taken: 1 leaves the dot check does not reach would go to a sector search"),
            "{}",
            escaped.summary()
        );
        escaped.assert_keeps_scalar_boxes();
    }

    /// Review E1 L4: `RUSTFLOW_ENVELOPE_RANK1` takes `rank-first` (also
    /// unset or empty), `fallback` or `standard`, and rejects anything else.
    #[test]
    fn the_rank1_order_switch_rejects_unknown_values() {
        use std::env::VarError;
        let parse = |value: &str| parse_rank1_order(Ok(value.to_string()));
        assert_eq!(parse_rank1_order(Err(VarError::NotPresent)).unwrap(), Rank1Order::RankFirst);
        assert_eq!(parse("").unwrap(), Rank1Order::RankFirst);
        assert_eq!(parse(" rank-first ").unwrap(), Rank1Order::RankFirst);
        assert_eq!(parse("fallback").unwrap(), Rank1Order::Fallback);
        assert_eq!(parse("standard\n").unwrap(), Rank1Order::Standard);
        for bad in ["rankfirst", "Standard", "d5b", "1"] {
            let error = parse(bad).unwrap_err().to_string();
            assert!(error.contains("RUSTFLOW_ENVELOPE_RANK1") && error.contains(bad), "{error}");
        }
    }

    /// E1: the rank-first elimination is not taken for a leaf the dot check
    /// does not reach unless that leaf would be kept as a master without a
    /// sector search; a leaf the dot check reaches never counts.
    #[test]
    fn rank_first_escapes_are_new_leaves_a_sector_search_would_take() {
        let known: HashSet<[i16; 3]> = [[2, 1, 1], [1, 1, 3]].into();
        // Settled: [1, 1, 1] and [2, 1, 1] only (inside, off the faces, checked).
        let settled = |p: &[i16; 3]| [[1, 1, 1], [2, 1, 1]].contains(p);
        let leaves = [[1, 1, 1], [2, 1, 1], [1, 1, 3], [1, 2, 2], [3, 1, 1]];
        assert_eq!(rank_first_escapes(&leaves, &known, settled), vec![[1, 2, 2], [3, 1, 1]]);
        assert!(rank_first_escapes(&leaves[..3], &known, settled).is_empty());
        assert!(rank_first_escapes(&leaves, &leaves.into_iter().collect(), |_| false).is_empty());
    }

    /// Review D5 M-1: the copy's leaves that make it not taken. A new leaf
    /// counts when it lies outside the box, in a routed sector, or above the
    /// targets' rank, also inside a sector whose box already holds rank 1
    /// (where it is on the rank face, not beyond); a leaf the dot check
    /// reaches never counts, nor a new scalar leaf inside the box.
    #[test]
    fn rank1_escapes_include_new_rank1_leaves_inside_ranked_sectors() {
        let ranked = [true, true, false, false];
        let routed = [true, false, true, false];
        // Rank bound 1 on `ranked`, 0 elsewhere; dots up to 2.
        let budget = |p: &[i16; 4]| if p.map(|n| n > 0) == ranked { (2, 1) } else { (2, 0) };
        let beyond = |p: &[i16; 4]| {
            let (_, dots, rank) = weight(p);
            let (d, r) = budget(p);
            dots > d || rank > r
        };
        let in_routed = |p: &[i16; 4]| p.map(|n| n > 0) == routed;
        let face = [1, 1, -1, 0];
        let outside = [3, 2, 1, 0];
        let routed_leaf = [1, 0, 1, 0];
        let inside = [2, 1, 0, 0];
        let known_leaf = [1, 1, 0, -1];
        let known: HashSet<[i16; 4]> = [known_leaf].into_iter().collect();
        assert!(!beyond(&face) && !beyond(&known_leaf));
        let leaves = [face, outside, routed_leaf, inside, known_leaf];
        let escapes = rank1_escapes(&leaves, &known, beyond, in_routed, 0);
        assert_eq!(escapes, vec![face, outside, routed_leaf]);
        // Targets of rank 1 allow a new rank-1 leaf on the face.
        let escapes = rank1_escapes(&leaves, &known, beyond, in_routed, 1);
        assert_eq!(escapes, vec![outside, routed_leaf]);
    }

    // -----------------------------------------------------------------------
    // The exact replay's schedule.

    /// A random modular system on `unknowns` columns: its rows, and the
    /// formation, pivots and rows of pivots of one elimination in row order.
    #[allow(clippy::type_complexity)]
    fn formed_system(
        next: &mut dyn FnMut() -> u64,
        unknowns: usize,
        rows: usize,
        width: u64,
    ) -> (Vec<Vec<(u32, u64)>>, BTreeMap<u32, Vec<u32>>, Vec<Option<Vec<(u32, u64)>>>, Vec<u32>) {
        let mut all = Vec::new();
        for _ in 0..rows {
            let lead = next() % unknowns as u64;
            let mut cols: Vec<u32> = std::iter::once(lead)
                .chain((0..next() % width).map(|_| lead + next() % (unknowns as u64 - lead)))
                .map(|c| c as u32)
                .collect();
            cols.sort_unstable();
            cols.dedup();
            all.push(cols.into_iter().map(|c| (c, 1 + next() % (P - 1))).collect::<Vec<_>>());
        }
        let (pivots, formation, row_of) = sequential_from(vec![None; unknowns], &all);
        let formation: BTreeMap<u32, Vec<u32>> = (0..unknowns as u32)
            .filter(|&c| pivots[c as usize].is_some())
            .map(|c| (c, formation[c as usize].clone()))
            .collect();
        let row_of = row_of.iter().map(|&r| if r == usize::MAX { u32::MAX } else { r as u32 }).collect();
        (all, formation, pivots, row_of)
    }

    /// The modular pivot of `row` along `used`, monic.
    fn modular_form(mut row: Vec<(u32, u64)>, used: &[&Vec<(u32, u64)>]) -> Vec<(u32, u64)> {
        for p in used {
            assert_eq!(row[0].0, p[0].0);
            let c = row[0].1;
            let mut m: BTreeMap<u32, u64> = row[1..].iter().copied().collect();
            for &(k, v) in &p[1..] {
                let e = m.entry(k).or_insert(0);
                *e = sub(*e, mul(c, v));
            }
            row = m.into_iter().filter(|e| e.1 != 0).collect();
        }
        let s = inv(row[0].1);
        row.iter_mut().for_each(|e| e.1 = mul(e.1, s));
        row
    }

    /// Counts the values alive: a helper is dropped after its last use.
    struct Counted(Vec<(u32, u64)>, Arc<AtomicUsize>);

    impl Drop for Counted {
        fn drop(&mut self) {
            self.1.fetch_sub(1, Atomic::SeqCst);
        }
    }

    fn threads(pool: &rayon::ThreadPool) -> impl Fn(usize, &(dyn Fn(usize) + Sync)) + '_ {
        move |n: usize, f: &(dyn Fn(usize) + Sync)| {
            use rayon::prelude::*;
            pool.install(|| (0..n).into_par_iter().for_each(f));
        }
    }

    /// Every schedule forms every pivot of a random elimination, on one
    /// thread and on four with any number of workers, each after the pivots
    /// it uses, keeps exactly the kept ones and frees every helper after its
    /// last use; its depths are those of a replay depth by depth.
    #[test]
    fn a_scheduled_replay_forms_every_pivot_after_its_uses_and_frees_its_helpers() {
        let helpers = private_helpers(8);
        let mut next = random(0x5eed_da9_0001);
        for (unknowns, rows, width) in [(1usize, 1usize, 1u64), (40, 60, 4), (400, 700, 6), (3000, 4000, 5)] {
            let (all, formation, pivots, row_of) = formed_system(&mut next, unknowns, rows, width);
            let mut leads: Vec<u32> = formation.keys().copied().collect();
            leads.sort_unstable_by_key(|&lead| row_of[lead as usize]);
            let schedule = Schedule::new(leads, &formation, |lead| 1 + formation[&lead].len() as u64);
            // Depths as `exact_pivots` counted them before the schedule.
            let mut depth: HashMap<u32, usize> = HashMap::new();
            for &lead in &schedule.leads {
                let d = formation[&lead].iter().map(|u| depth[u] + 1).max().unwrap_or(0);
                depth.insert(lead, d);
            }
            assert_eq!(schedule.depths, depth.values().max().map_or(0, |d| d + 1));
            let keep: Vec<bool> = schedule.leads.iter().map(|&lead| lead % 7 == 0).collect();
            for workers in [1usize, 3, 4, 9] {
                let alive = Arc::new(AtomicUsize::new(0));
                let peak = AtomicUsize::new(0);
                let formed: Vec<AtomicUsize> = (0..schedule.leads.len()).map(|_| AtomicUsize::new(0)).collect();
                let form = |k: usize, used: &[&Counted], _: Parallel<'_>| -> Result<std::result::Result<Counted, String>> {
                    for &u in &schedule.uses[k] {
                        assert_eq!(formed[u as usize].load(Atomic::SeqCst), 1, "a use formed first");
                    }
                    let lead = schedule.leads[k];
                    let used: Vec<&Vec<(u32, u64)>> = used.iter().map(|c| &c.0).collect();
                    let row = modular_form(all[row_of[lead as usize] as usize].clone(), &used);
                    assert_eq!(Some(&row), pivots[lead as usize].as_ref());
                    formed[k].fetch_add(1, Atomic::SeqCst);
                    peak.fetch_max(alive.fetch_add(1, Atomic::SeqCst) + 1, Atomic::SeqCst);
                    Ok(Ok(Counted(row, alive.clone())))
                };
                // A kept value is finished only after every formation using it.
                let position: HashMap<u32, usize> = schedule.leads.iter().enumerate().map(|(k, &lead)| (lead, k)).collect();
                let finished = AtomicUsize::new(0);
                let finish = |value: Counted, _: Parallel<'_>| {
                    let k = position[&value.0[0].0];
                    assert!(keep[k], "only kept values are finished");
                    for &u in &schedule.users[k] {
                        assert_eq!(formed[u as usize].load(Atomic::SeqCst), 1, "finished after its last use");
                    }
                    finished.fetch_add(1, Atomic::SeqCst);
                    value
                };
                let kept = replay(&schedule, &keep, workers, &form, &finish).unwrap().unwrap();
                assert_eq!(helpers.load(Atomic::SeqCst), 0, "every helper returned");
                assert_eq!(finished.load(Atomic::SeqCst), keep.iter().filter(|&&k| k).count());
                assert!(formed.iter().all(|f| f.load(Atomic::SeqCst) == 1));
                assert_eq!(alive.load(Atomic::SeqCst), keep.iter().filter(|&&k| k).count(), "helpers freed");
                for (k, value) in kept.iter().enumerate() {
                    assert_eq!(value.is_some(), keep[k]);
                    if let Some(value) = value {
                        assert_eq!(Some(&value.0), pivots[schedule.leads[k] as usize].as_ref());
                    }
                }
                if unknowns >= 3000 {
                    assert!(peak.load(Atomic::SeqCst) < schedule.leads.len(), "a helper outlives its uses");
                }
            }
        }
    }

    /// A disagreement stops the replay with the disagreement a replay depth
    /// by depth meets first, whatever the workers and their timing; a failed
    /// check (cancellation) ends it with that error, and a panic in a
    /// formation resumes on the caller without leaving a worker waiting.
    #[test]
    fn a_scheduled_replay_reports_the_first_disagreement_by_depth_and_stops_on_errors() {
        let helpers = private_helpers(8);
        let mut next = random(0x5eed_da9_0002);
        let (all, formation, _, row_of) = formed_system(&mut next, 600, 900, 5);
        let mut leads: Vec<u32> = formation.keys().copied().collect();
        leads.sort_unstable_by_key(|&lead| row_of[lead as usize]);
        let schedule = Schedule::new(leads, &formation, |lead| 1 + formation[&lead].len() as u64);
        let keep = vec![true; schedule.leads.len()];
        let n = schedule.leads.len();
        for trial in 0..12 {
            let failing: Vec<bool> = (0..n).map(|_| next() % 40 == 0).collect();
            let expected = (0..n).filter(|&k| failing[k]).min_by_key(|&k| schedule.rank[k]);
            for workers in [1, 4, 16] {
                let form = |k: usize, used: &[&Vec<(u32, u64)>], _: Parallel<'_>| -> Result<std::result::Result<Vec<(u32, u64)>, String>> {
                    if (k + trial) % 3 == 0 {
                        std::thread::yield_now();
                    }
                    if failing[k] {
                        return Ok(Err(format!("row {k}")));
                    }
                    let lead = schedule.leads[k];
                    Ok(Ok(modular_form(all[row_of[lead as usize] as usize].clone(), used)))
                };
                let outcome = replay(&schedule, &keep, workers, &form, &|v, _| v).unwrap();
                match expected {
                    Some(k) => assert_eq!(outcome.err(), Some(format!("row {k}"))),
                    None => assert!(outcome.is_ok()),
                }
            }
        }
        // A failed check (cancellation): every later formation's check
        // fails too, and the replay ends with the error.
        let cancelled = std::sync::atomic::AtomicBool::new(false);
        let form = |k: usize, used: &[&Vec<(u32, u64)>], _: Parallel<'_>| -> Result<std::result::Result<Vec<(u32, u64)>, String>> {
            if k == n / 3 {
                cancelled.store(true, Atomic::SeqCst);
            }
            if cancelled.load(Atomic::SeqCst) {
                return Err(crate::Error::Cancelled);
            }
            let lead = schedule.leads[k];
            Ok(Ok(modular_form(all[row_of[lead as usize] as usize].clone(), used)))
        };
        for workers in [1, 4, 16] {
            cancelled.store(false, Atomic::SeqCst);
            assert!(matches!(replay(&schedule, &keep, workers, &form, &|v, _| v), Err(crate::Error::Cancelled)));
        }
        // A panic inside `form`.
        let form = |k: usize, used: &[&Vec<(u32, u64)>], _: Parallel<'_>| -> Result<std::result::Result<Vec<(u32, u64)>, String>> {
            assert!(k != n / 2, "formation panics");
            let lead = schedule.leads[k];
            Ok(Ok(modular_form(all[row_of[lead as usize] as usize].clone(), used)))
        };
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| replay(&schedule, &keep, 4, &form, &|v, _| v)));
        assert!(outcome.is_err());
        // Review D2 M1: a panic inside `finish` (called from `release` after
        // `form` succeeds) must unwind cleanly to the caller on 4 workers
        // instead of hanging waiting workers on `changed`.
        let form_ok = |k: usize, used: &[&Vec<(u32, u64)>], _: Parallel<'_>| -> Result<std::result::Result<Vec<(u32, u64)>, String>> {
            let lead = schedule.leads[k];
            Ok(Ok(modular_form(all[row_of[lead as usize] as usize].clone(), used)))
        };
        let finish_count = AtomicUsize::new(0);
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            replay(&schedule, &keep, 4, &form_ok, &|v, _| {
                assert!(finish_count.fetch_add(1, Atomic::SeqCst) != 1, "finish panics");
                v
            })
        }));
        assert!(outcome.is_err());
        assert_eq!(helpers.load(Atomic::SeqCst), 0, "every helper returned");
    }

    /// A formation's `spread` runs every item exactly once, on the waiting
    /// workers when there are any (a chain leaves all but one waiting), and
    /// a panic in an item, on whichever thread, resumes on the caller.
    #[test]
    fn a_formation_spreads_its_items_over_the_waiting_workers() {
        let helpers = private_helpers(8);
        let n = 40u32;
        // A chain: every pivot uses the one before it.
        let formation: BTreeMap<u32, Vec<u32>> = (0..n).map(|c| (c, (c > 0).then(|| c - 1).into_iter().collect())).collect();
        let schedule = Schedule::new((0..n).collect(), &formation, |_| 1);
        let keep = vec![true; n as usize];
        let helped = AtomicUsize::new(0);
        let form = |k: usize, used: &[&u64], spread: Parallel<'_>| -> Result<std::result::Result<u64, String>> {
            let owner = std::thread::current().id();
            let items: Vec<AtomicUsize> = (0..257).map(|_| AtomicUsize::new(0)).collect();
            spread(items.len(), &|item| {
                // Long enough for a waiting worker to take items.
                let started = Instant::now();
                while started.elapsed() < Duration::from_micros(20) {
                    std::hint::spin_loop();
                }
                items[item].fetch_add(1, Atomic::SeqCst);
                if std::thread::current().id() != owner {
                    helped.fetch_add(1, Atomic::SeqCst);
                }
            });
            assert!(items.iter().all(|i| i.load(Atomic::SeqCst) == 1), "every item once");
            Ok(Ok(used.first().map_or(0, |&&u| u) + k as u64))
        };
        for workers in [1, 4] {
            let formed = replay(&schedule, &keep, workers, &form, &|v, _| v).unwrap().unwrap();
            let expected: Vec<Option<u64>> = (0..n as u64).map(|k| Some(k * (k + 1) / 2)).collect();
            assert_eq!(formed, expected);
        }
        eprintln!("{} of {} items ran on waiting workers", helped.load(Atomic::SeqCst), n * 257);
        let form = |k: usize, _: &[&u64], spread: Parallel<'_>| -> Result<std::result::Result<u64, String>> {
            spread(64, &|item| {
                assert!(k != 20 || item != 63, "an item panics");
            });
            Ok(Ok(k as u64))
        };
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| replay(&schedule, &keep, 4, &form, &|v, _| v)));
        assert!(outcome.is_err());
        assert_eq!(helpers.load(Atomic::SeqCst), 0, "every helper returned");
    }

    /// A helper count of `cap` threads, leaked, that [`with_helpers`] calls
    /// on this thread reserve against (`HELPER_POOL`), so that tests running
    /// at once neither share nor exhaust the process's helpers.
    fn private_helpers(cap: usize) -> &'static AtomicUsize {
        let count: &'static AtomicUsize = Box::leak(Box::new(AtomicUsize::new(0)));
        HELPER_POOL.set(Some((count, cap)));
        count
    }

    fn panic_message(payload: &(dyn std::any::Any + Send)) -> String {
        payload
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| payload.downcast_ref::<&str>().map(|m| m.to_string()))
            .unwrap_or_default()
    }

    fn spin(time: Duration) {
        let started = Instant::now();
        while started.elapsed() < time {
            std::hint::spin_loop();
        }
    }

    /// Concurrent replays start no more helpers between them than their
    /// bound, each forming on its caller's thread with the helpers free (none
    /// at all when the bound is used up), and return every helper; a panic
    /// on a helper or on the caller resumes on the caller with its message
    /// and returns the helpers too.
    #[test]
    fn concurrent_replays_share_a_bounded_set_of_helpers() {
        let cap = 5;
        let count = private_helpers(cap);
        // 400 independent positions, then 40 using 10 of them each.
        let n = 440u32;
        let formation: BTreeMap<u32, Vec<u32>> = (0..n)
            .map(|c| (c, if c < 400 { Vec::new() } else { ((c - 400) * 10..(c - 400) * 10 + 10).collect() }))
            .collect();
        let schedule = Schedule::new((0..n).collect(), &formation, |_| 1);
        let keep = vec![true; n as usize];
        let expected: Vec<Option<u64>> = (0..n as usize)
            .map(|k| {
                let lead = schedule.leads[k];
                Some(formation[&lead].iter().map(|&u| u64::from(u)).sum::<u64>() + u64::from(lead))
            })
            .collect();
        let forming = AtomicUsize::new(0);
        let peak = AtomicUsize::new(0);
        let most = AtomicUsize::new(0);
        let form = |k: usize, used: &[&u64], _: Parallel<'_>| -> Result<std::result::Result<u64, String>> {
            peak.fetch_max(forming.fetch_add(1, Atomic::SeqCst) + 1, Atomic::SeqCst);
            most.fetch_max(count.load(Atomic::SeqCst), Atomic::SeqCst);
            spin(Duration::from_micros(50));
            forming.fetch_sub(1, Atomic::SeqCst);
            Ok(Ok(used.iter().map(|&&u| u).sum::<u64>() + u64::from(schedule.leads[k])))
        };
        let callers = 4;
        std::thread::scope(|scope| {
            for _ in 0..callers {
                scope.spawn(|| {
                    HELPER_POOL.set(Some((count, cap)));
                    assert_eq!(replay(&schedule, &keep, 16, &form, &|v, _| v).unwrap().unwrap(), expected);
                });
            }
        });
        assert!(most.load(Atomic::SeqCst) <= cap, "at most {cap} helpers at once");
        assert!(peak.load(Atomic::SeqCst) <= callers + cap, "{} formations at once", peak.load(Atomic::SeqCst));
        assert_eq!(count.load(Atomic::SeqCst), 0, "every helper returned");
        // No helper free: the caller forms alone.
        count.store(cap, Atomic::SeqCst);
        let caller = std::thread::current().id();
        let alone = |k: usize, used: &[&u64], spread: Parallel<'_>| {
            assert_eq!(std::thread::current().id(), caller);
            form(k, used, spread)
        };
        assert_eq!(replay(&schedule, &keep, 16, &alone, &|v, _| v).unwrap().unwrap(), expected);
        assert_eq!(count.load(Atomic::SeqCst), cap);
        count.store(0, Atomic::SeqCst);
        // Panics keep their message.
        let outcome = std::panic::catch_unwind(|| {
            with_helpers(3, 16, "envelope-test", &|k, _| assert!(k != 2, "helper two panics"), |top| top.started())
        });
        assert_eq!(panic_message(&*outcome.unwrap_err()), "helper two panics");
        assert_eq!(count.load(Atomic::SeqCst), 0);
        let outcome = std::panic::catch_unwind(|| {
            with_helpers(3, 16, "envelope-test", &|_, _| (), |top| assert!(top.started() > 3, "the caller panics"))
        });
        assert_eq!(panic_message(&*outcome.unwrap_err()), "the caller panics");
        assert_eq!(count.load(Atomic::SeqCst), 0);
        // A formation's panic on a helper reaches the caller of the replay.
        let failing = |k: usize, used: &[&u64], spread: Parallel<'_>| {
            assert!(k != 300, "position 300 panics");
            form(k, used, spread)
        };
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            replay(&schedule, &keep, 16, &failing, &|v, _| v)
        }));
        assert_eq!(panic_message(&*outcome.unwrap_err()), "position 300 panics");
        assert_eq!(count.load(Atomic::SeqCst), 0);
        HELPER_POOL.set(None);
    }

    /// Review E2a M2: a call reserves threads only within one fewer than its
    /// workers, so that the calls of a fit with `W` workers share `W - 1`
    /// threads beside their callers on a machine with more CPUs; the
    /// envelope pool's parallel work (`install_bounded`) takes its threads
    /// beyond the caller's from the same count, and runs on one pool thread
    /// when none is free.
    #[test]
    fn helpers_and_the_envelope_pool_stay_within_the_calls_workers() {
        let count = private_helpers(8);
        let release = std::sync::atomic::AtomicBool::new(false);
        let most = AtomicUsize::new(0);
        let wait = |_: usize, _: &dyn TopUp| {
            most.fetch_max(count.load(Atomic::SeqCst), Atomic::SeqCst);
            while !release.load(Atomic::SeqCst) {
                std::thread::sleep(Duration::from_millis(1));
            }
        };
        // Three workers: two helpers beside the caller, of eight free.
        let ((), started) = with_helpers(8, 3, "envelope-test", &wait, |top| {
            assert_eq!(top.started(), 2);
            assert_eq!(top.top_up(), 2, "no third helper for three workers");
            release.store(true, Atomic::SeqCst);
        });
        assert_eq!((started, most.load(Atomic::SeqCst), count.load(Atomic::SeqCst)), (2, 2, 0));
        // The pool's threads beyond the caller's are reserved alike.
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let (at_once, peak) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let item = |_: usize| {
            peak.fetch_max(at_once.fetch_add(1, Atomic::SeqCst) + 1, Atomic::SeqCst);
            most.fetch_max(count.load(Atomic::SeqCst), Atomic::SeqCst);
            spin(Duration::from_micros(300));
            at_once.fetch_sub(1, Atomic::SeqCst);
        };
        // Held elsewhere, of the three the pool's four threads may reserve.
        for (held, threads) in [(0, 4), (2, 2), (3, 1), (8, 1)] {
            count.store(held, Atomic::SeqCst);
            peak.store(0, Atomic::SeqCst);
            most.store(0, Atomic::SeqCst);
            install_bounded(&pool, 200, &item);
            assert!(peak.load(Atomic::SeqCst) <= threads, "{held} held: {} at once", peak.load(Atomic::SeqCst));
            assert!(most.load(Atomic::SeqCst) <= 8, "{held} held: {} reserved", most.load(Atomic::SeqCst));
            assert_eq!(count.load(Atomic::SeqCst), held, "the pool's threads are returned");
        }
        // Four pool threads: three reserved beside the caller's.
        count.store(0, Atomic::SeqCst);
        most.store(0, Atomic::SeqCst);
        install_bounded(&pool, 200, &item);
        assert!(most.load(Atomic::SeqCst) <= 3, "{} reserved", most.load(Atomic::SeqCst));
        assert_eq!(count.load(Atomic::SeqCst), 0);
        HELPER_POOL.set(None);
    }

    /// Review E2a M1: a call that found no thread free starts helpers once
    /// threads come free (`TopUp::top_up`, by its caller or its helpers),
    /// up to its `wanted` alive at once, and a helper returns its thread
    /// when it ends. A replay that starts while others hold every thread
    /// gets helpers as soon as they are returned.
    #[test]
    fn calls_top_up_their_helpers_as_threads_come_free() {
        let count = private_helpers(3);
        count.store(3, Atomic::SeqCst);
        let release = std::sync::atomic::AtomicBool::new(false);
        let ran = Mutex::new(Vec::new());
        let wait = |k: usize, _: &dyn TopUp| {
            ran.lock().unwrap().push(k);
            while !release.load(Atomic::SeqCst) {
                std::thread::sleep(Duration::from_millis(1));
            }
        };
        let ((), started) = with_helpers(3, 16, "envelope-test", &wait, |top| {
            assert_eq!(top.started(), 0, "every thread is held elsewhere");
            assert_eq!(top.top_up(), 0);
            // Two are returned elsewhere: both start.
            count.store(1, Atomic::SeqCst);
            assert_eq!(top.top_up(), 2);
            assert_eq!(count.load(Atomic::SeqCst), 3);
            assert_eq!(top.top_up(), 2, "none free");
            release.store(true, Atomic::SeqCst);
        });
        let mut ran = ran.into_inner().unwrap();
        ran.sort_unstable();
        assert_eq!((started, ran), (2, vec![1, 2]));
        assert_eq!(count.load(Atomic::SeqCst), 1, "both helpers returned their threads");
        // A replay of 400 independent positions starts with none free; its
        // tenth formation returns every thread, and the workers start
        // helpers for the formable positions left.
        count.store(3, Atomic::SeqCst);
        let n = 400u32;
        let formation: BTreeMap<u32, Vec<u32>> = (0..n).map(|c| (c, Vec::new())).collect();
        let schedule = Schedule::new((0..n).collect(), &formation, |_| 1);
        let keep = vec![true; n as usize];
        let formed = AtomicUsize::new(0);
        let caller = std::thread::current().id();
        let elsewhere = AtomicUsize::new(0);
        let form = |k: usize, _: &[&u64], _: Parallel<'_>| -> Result<std::result::Result<u64, String>> {
            if formed.fetch_add(1, Atomic::SeqCst) == 9 {
                count.store(0, Atomic::SeqCst);
            }
            if std::thread::current().id() != caller {
                elsewhere.fetch_add(1, Atomic::SeqCst);
            }
            spin(Duration::from_micros(200));
            Ok(Ok(k as u64))
        };
        let helpers = AtomicUsize::new(0);
        let values = replay_counted(&schedule, &keep, 4, &form, &|v, _| v, &helpers).unwrap().unwrap();
        assert_eq!(values, (0..n as u64).map(Some).collect::<Vec<_>>());
        assert!((1..=3).contains(&helpers.load(Atomic::SeqCst)), "{} helpers", helpers.load(Atomic::SeqCst));
        assert!(elsewhere.load(Atomic::SeqCst) > 0, "the helpers formed");
        assert_eq!(count.load(Atomic::SeqCst), 0, "every helper returned");
        HELPER_POOL.set(None);
    }

    /// The values a formation used last are finished together, spread over
    /// the workers waiting for formable positions, and a value finished on
    /// its own gets their `spread`: D2603 part0's last formation used about
    /// 14,000 pivots, and its longest pivots have thousands of entries.
    ///
    /// Review E4 M2: deterministic under any host load. The formations that
    /// precede a finish wait until the three other workers wait
    /// ([`REPLAY_IDLE`]), instead of sleeping 20 ms; the first part of a
    /// spread finish waits until another thread takes a part (each wait at
    /// most a minute, then the test fails), instead of racing the waiting
    /// workers' wake-up against 32 ms of spinning.
    #[test]
    fn the_values_a_formation_used_last_are_finished_on_the_waiting_workers() {
        let count = private_helpers(3);
        let idle: &'static AtomicUsize = Box::leak(Box::new(AtomicUsize::new(0)));
        REPLAY_IDLE.set(Some(idle));
        let deadline = || Instant::now() + Duration::from_secs(60);
        // Wait, at most a minute, until `done` holds.
        let wait_until = |what: &str, done: &dyn Fn() -> bool| {
            let until = deadline();
            while !done() {
                assert!(Instant::now() < until, "timed out waiting until {what}");
                std::thread::sleep(Duration::from_millis(1));
            }
        };
        // A spread's first thread waits until another one takes a part.
        let rendezvous = |threads: &Mutex<HashSet<std::thread::ThreadId>>| {
            let first = {
                let mut seen = threads.lock().unwrap();
                seen.insert(std::thread::current().id());
                seen.len() == 1
            };
            if first {
                let until = deadline();
                while threads.lock().unwrap().len() < 2 && Instant::now() < until {
                    std::thread::sleep(Duration::from_millis(1));
                }
            }
        };
        // `m` leaves, a centre using them all, then a chain of two.
        let m = 256u32;
        let formation: BTreeMap<u32, Vec<u32>> = (0..m + 3)
            .map(|c| {
                let used = match c {
                    c if c < m => Vec::new(),
                    c if c == m => (0..m).collect(),
                    c => vec![c - 1],
                };
                (c, used)
            })
            .collect();
        let schedule = Schedule::new((0..m + 3).collect(), &formation, |_| 1);
        let keep = vec![true; schedule.leads.len()];
        let form = |k: usize, used: &[&u64], _: Parallel<'_>| -> Result<std::result::Result<u64, String>> {
            let lead = schedule.leads[k];
            if lead == m || lead == m + 1 {
                // The centre releases the leaves, and the next one the
                // centre, once the three other workers wait (nothing else is
                // formable while it forms).
                wait_until("the other workers wait", &|| idle.load(Atomic::SeqCst) == 3);
            }
            Ok(Ok(used.iter().map(|&&u| u).sum::<u64>() + u64::from(lead)))
        };
        let centre = u64::from(m) * u64::from(m - 1) / 2 + u64::from(m);
        let leaves = Mutex::new(HashSet::new());
        let parts = Mutex::new(HashSet::new());
        let finished = AtomicUsize::new(0);
        let finish = |value: u64, spread: Parallel<'_>| {
            finished.fetch_add(1, Atomic::SeqCst);
            if value < u64::from(m) {
                rendezvous(&leaves);
            } else if value == centre {
                spread(64, &|_| rendezvous(&parts));
            }
            value
        };
        let formed = replay(&schedule, &keep, 4, &form, &finish).unwrap().unwrap();
        assert!(formed.iter().all(Option::is_some));
        assert_eq!(finished.load(Atomic::SeqCst), schedule.leads.len());
        assert!(leaves.lock().unwrap().len() > 1, "the leaves were finished on one thread");
        assert!(parts.lock().unwrap().len() > 1, "the centre was finished on one thread");
        assert_eq!(count.load(Atomic::SeqCst), 0);
        REPLAY_IDLE.set(None);
        HELPER_POOL.set(None);
    }

    /// Two parameters, `x` and `y`, of exact test rows.
    fn exact_parameters() -> CoefficientPolynomial {
        let variables = ["envelope_test::x", "envelope_test::y"]
            .iter()
            .map(|name| {
                symbolica::poly::PolyVariable::Symbol(
                    Atom::parse(name, "envelope_test", Default::default()).unwrap().get_symbol().unwrap(),
                )
            })
            .collect::<Vec<_>>();
        CoefficientPolynomial::new(&Z, None, Arc::new(variables))
    }

    /// `poly` at `point` modulo the prime.
    fn poly_at(poly: &CoefficientPolynomial, point: &[u64]) -> u64 {
        let mut total = 0u64;
        for monomial in poly {
            let mut product = integer_mod(monomial.coefficient);
            for (variable, &e) in monomial.exponents.iter().enumerate() {
                product = mul(product, pow(point[variable], u64::from(e)));
            }
            total = add(total, product);
        }
        total
    }

    /// `c` at `point` modulo the prime, if its denominator does not vanish.
    fn value_at(c: &Coefficient, point: &[u64]) -> Option<u64> {
        let denominator = poly_at(&c.denominator, point);
        (denominator != 0).then(|| mul(poly_at(&c.numerator, point), inv(denominator)))
    }

    fn to_exact(row: &[(u32, Coefficient)]) -> Vec<(u32, Exact)> {
        row.iter()
            .map(|(column, c)| (*column, Exact::from_num_den(c.numerator.clone(), c.denominator.clone())))
            .collect()
    }

    /// A random sparse system over Q(x, y): entries are polynomials of
    /// degree at most one (source rows) or rational constants (as route rows
    /// have).
    fn exact_system(next: &mut dyn FnMut() -> u64, unknowns: usize, rows: usize) -> Vec<Vec<(u32, Coefficient)>> {
        let zero = exact_parameters();
        let small = |next: &mut dyn FnMut() -> u64| Integer::from((next() % 7) as i64 - 3);
        let mut out = Vec::new();
        while out.len() < rows {
            let lead = next() % unknowns as u64;
            let mut cols: Vec<u32> = std::iter::once(lead)
                .chain((0..next() % 4).map(|_| lead + next() % (unknowns as u64 - lead)))
                .map(|c| c as u32)
                .collect();
            cols.sort_unstable();
            cols.dedup();
            let mut row = Vec::new();
            for c in cols {
                let (numerator, denominator) = if next() % 4 == 0 {
                    (zero.constant(small(next)), zero.constant(Integer::from(1 + (next() % 5) as i64)))
                } else {
                    let mut p = zero.clone();
                    p.append_monomial(small(next), &[0, 0]);
                    p.append_monomial(small(next), &[1, 0]);
                    p.append_monomial(small(next), &[0, 1]);
                    (p, zero.one())
                };
                let value = <Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
                    numerator,
                    denominator,
                    &Z,
                    true,
                );
                if !value.is_zero() {
                    row.push((c, value));
                }
            }
            if !row.is_empty() {
                out.push(row);
            }
        }
        out
    }

    /// The exact pivots of a sequential replay along `formation`, by lead.
    fn sequential_exact(
        rows: &[Vec<(u32, Coefficient)>],
        formation: &BTreeMap<u32, Vec<u32>>,
        row_of: &[u32],
    ) -> BTreeMap<u32, Vec<(u32, Coefficient)>> {
        let mut leads: Vec<u32> = formation.keys().copied().collect();
        leads.sort_unstable_by_key(|&lead| row_of[lead as usize]);
        let mut pivots: BTreeMap<u32, Vec<(u32, Coefficient)>> = BTreeMap::new();
        for lead in leads {
            let mut row = rows[row_of[lead as usize] as usize].clone();
            for used in &formation[&lead] {
                assert_eq!(row[0].0, *used);
                let factor = row[0].1.clone();
                let mut m: BTreeMap<u32, Coefficient> = row.into_iter().skip(1).collect();
                for (c, p) in &pivots[used][1..] {
                    let product = &factor * p;
                    let value = match m.remove(c) {
                        Some(v) => &v - &product,
                        None => -product,
                    };
                    m.insert(*c, value);
                }
                row = m.into_iter().filter(|e| !e.1.is_zero()).collect();
            }
            assert_eq!(row[0].0, lead);
            let scale = row[0].1.clone();
            pivots.insert(lead, row.into_iter().map(|(c, v)| (c, &v / &scale)).collect());
        }
        pivots
    }

    /// The scheduled exact replay over Q(x, y) forms the pivots of a
    /// sequential exact replay, identical as canonical rational functions,
    /// and checks each against its modular pivot; a wrong modular value or
    /// a row that leaves its formation is named, and a failed check stops a
    /// long formation within 64 subtractions.
    #[test]
    fn the_exact_replay_forms_the_sequential_exact_pivots_and_checks_their_modular_images() {
        let helpers = private_helpers(8);
        let mut next = random(0x5eed_da9_0003);
        let point = [12_345_678_901u64, 987_654_321_123];
        let never = || Ok(());
        let field = ExactField::new(exact_parameters().get_vars());
        let serial = |n: usize, f: &(dyn Fn(usize) + Sync)| (0..n).for_each(f);
        let exact_at = |c: &Exact| exact_value(c, &|poly| poly_at(poly, &point));
        for (unknowns, rows) in [(12usize, 16usize), (40, 60), (90, 130), (160, 230)] {
            let exact = exact_system(&mut next, unknowns, rows);
            let modular: Vec<Vec<(u32, u64)>> = exact
                .iter()
                .map(|row| row.iter().map(|(c, v)| (*c, value_at(v, &point).unwrap())).filter(|e| e.1 != 0).collect())
                .collect();
            let (pivots, formation, row_of) = sequential_from(vec![None; unknowns], &modular);
            let formation: BTreeMap<u32, Vec<u32>> = (0..unknowns as u32)
                .filter(|&c| pivots[c as usize].is_some())
                .map(|c| (c, formation[c as usize].clone()))
                .collect();
            let row_of: Vec<u32> = row_of.iter().map(|&r| if r == usize::MAX { u32::MAX } else { r as u32 }).collect();
            let reference = sequential_exact(&exact, &formation, &row_of);
            let mut leads: Vec<u32> = formation.keys().copied().collect();
            leads.sort_unstable_by_key(|&lead| row_of[lead as usize]);
            let schedule = Schedule::new(leads, &formation, |lead| 1 + formation[&lead].len() as u64);
            let keep: Vec<bool> = schedule.leads.iter().map(|&lead| lead % 3 != 1).collect();
            let table = |lead: u32| {
                let p = pivots[lead as usize].as_ref().unwrap();
                (p.iter().map(|e| e.0).collect::<Vec<_>>(), p.iter().map(|e| e.1).collect::<Vec<_>>())
            };
            for (workers, eager) in [(1, false), (4, false), (4, true)] {
                for wrong in [None, schedule.leads.last().copied()] {
                    let form = |k: usize, used: &[&Vec<(u32, Exact)>], spread: Parallel<'_>| {
                        // Eagerly: every subtraction spread over the idle workers.
                        let spread = if eager {
                            Spread { run: spread, after: Duration::ZERO, entries: 1 }
                        } else {
                            Spread::new(spread)
                        };
                        let lead = schedule.leads[k];
                        let (columns, mut values) = table(lead);
                        if wrong == Some(lead) {
                            *values.last_mut().unwrap() = add(*values.last().unwrap(), 1);
                        }
                        form_exact(
                            &field,
                            to_exact(&exact[row_of[lead as usize] as usize]),
                            used,
                            lead,
                            (&columns, &values),
                            &exact_at,
                            &never,
                            &|id| format!("#{id}"),
                            spread,
                        )
                    };
                    let canonical = |row: Vec<(u32, Exact)>, _: Parallel<'_>| -> Vec<(u32, Coefficient)> {
                        row.into_iter().map(|(column, c)| (column, exact_rational(&c))).collect()
                    };
                    let outcome = replay(&schedule, &keep, workers, &form, &canonical).unwrap();
                    assert_eq!(helpers.load(Atomic::SeqCst), 0, "every helper returned");
                    match wrong {
                        Some(lead) => assert_eq!(
                            outcome.err(),
                            Some(format!("the exact pivot of #{lead} differs from its modular image"))
                        ),
                        None => {
                            let formed = outcome.unwrap();
                            for (k, value) in formed.into_iter().enumerate() {
                                let lead = schedule.leads[k];
                                assert_eq!(value.is_some(), keep[k]);
                                if let Some(value) = value {
                                    assert_eq!(value, reference[&lead], "pivot {lead}");
                                }
                            }
                        }
                    }
                }
            }
            // A row reduced by a pivot it does not lead with leaves its formation.
            if let Some((&lead, used)) = formation.iter().find(|(_, used)| !used.is_empty()) {
                let wrong_first = to_exact(&reference[&lead]);
                let (columns, values) = table(lead);
                let outcome = form_exact(
                    &field,
                    to_exact(&exact[row_of[used[0] as usize] as usize]),
                    &[&wrong_first],
                    lead,
                    (&columns, &values),
                    &exact_at,
                    &never,
                    &|id| format!("#{id}"),
                    Spread::new(&serial),
                )
                .unwrap();
                assert!(outcome.is_err());
            }
        }
        // A long formation stops within 64 subtractions of a failed check.
        let one = field.one();
        let pivots: Vec<Vec<(u32, Exact)>> = (0..300u32).map(|c| vec![(c, one.clone()), (c + 1, one.clone())]).collect();
        let used: Vec<&Vec<(u32, Exact)>> = pivots.iter().collect();
        let checks = AtomicUsize::new(0);
        let check = || {
            if checks.fetch_add(1, Atomic::SeqCst) == 2 { Err(crate::Error::Cancelled) } else { Ok(()) }
        };
        let outcome = form_exact(&field, vec![(0, one.clone())], &used, 300, (&[300], &[1]), &exact_at, &check, &|id| {
            format!("#{id}")
        }, Spread::new(&serial));
        assert!(matches!(outcome, Err(crate::Error::Cancelled)));
        assert_eq!(checks.load(Atomic::SeqCst), 3);
        let outcome = form_exact(&field, vec![(0, one.clone())], &used, 300, (&[300], &[1]), &exact_at, &never, &|id| {
            format!("#{id}")
        }, Spread::new(&serial));
        // 1 - 1 + 1 - ...: (-1)^300 at column 300, monic.
        assert_eq!(outcome.unwrap().unwrap(), vec![(300, one)]);
    }

    #[test]
    fn factored_guards_extract_unique_nonconstant_denominator_bases() {
        let variables = Arc::new(vec![
            PolyVariable::Symbol(symbol!("envelope_guard_test::d")),
            PolyVariable::Symbol(symbol!("envelope_guard_test::x")),
        ]);
        let poly = |text: &str| -> CoefficientPolynomial {
            Atom::parse(text, "envelope_guard_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
                .unwrap()
                .numerator
        };
        let mut guards = ahash::HashSet::default();
        // Constant denominator emits no guard.
        let constant_den = Exact::from_num_den(poly("d + x"), poly("6"));
        let r = exact_rational_with_guards(&constant_den, &mut guards);
        assert!(r.denominator.is_constant());
        assert!(guards.is_empty());

        // Composite denominator (d - 4)^2 * (x + 1) * (d - 2*x) emits its
        // irreducible nonconstant bases once each, not their expanded product.
        let field = ExactField::new(variables.clone());
        let a = Exact::from_num_den(poly("1"), poly("(d - 4)^2 * (x + 1)"));
        let b = Exact::from_num_den(poly("1"), poly("(d - 4) * (d - 2*x)"));
        let sum = field.add(&a, &b);
        let r = exact_rational_with_guards(&sum, &mut guards);
        assert!(!r.denominator.is_constant());
        assert_eq!(
            guards,
            [poly("d - 4"), poly("x + 1"), poly("d - 2*x")]
                .into_iter()
                .collect()
        );

        // A factor that completely cancels against the numerator does not enter.
        let mut cancelled_guards = ahash::HashSet::default();
        let cancelled = Exact::from_num_den(poly("(d - 4) * (x + 2)"), poly("(d - 4) * (x + 1)"));
        let _ = exact_rational_with_guards(&cancelled, &mut cancelled_guards);
        assert_eq!(cancelled_guards, [poly("x + 1")].into_iter().collect());
    }

    /// A long row is made canonical in parts spread over the workers, with
    /// the entries and guards of a conversion entry by entry, the monic lead
    /// recording none.
    #[test]
    fn a_long_row_is_made_canonical_in_parts_as_entry_by_entry() {
        let pool = pool4();
        let four = threads(&pool);
        let serial = |n: usize, f: &(dyn Fn(usize) + Sync)| (0..n).for_each(f);
        let variables = Arc::new(vec![
            PolyVariable::Symbol(symbol!("envelope_guard_test::d")),
            PolyVariable::Symbol(symbol!("envelope_guard_test::x")),
        ]);
        let poly = |text: &str| -> CoefficientPolynomial {
            Atom::parse(text, "envelope_guard_test", Default::default())
                .unwrap()
                .try_to_rational_polynomial(&Q, &Z, Some(variables.clone()))
                .unwrap()
                .numerator
        };
        for len in [1, CANONICAL_PART, CANONICAL_PART + 1, 3 * CANONICAL_PART + 17] {
            let row = || -> Vec<(u32, Exact)> {
                (0..len)
                    .map(|i| {
                        let (numerator, denominator) = match i {
                            0 => (poly("1"), poly("d - 999")),
                            i if i % 5 == 0 => (poly(&format!("d + {i}")), poly(&format!("{}", 1 + i % 7))),
                            i => (
                                poly(&format!("d*x - {}", i % 11)),
                                poly(&format!("(d - {}) * (x + {})^2", i % 13, i % 17)),
                            ),
                        };
                        (3 * i as u32, Exact::from_num_den(numerator, denominator))
                    })
                    .collect()
            };
            let reference = row();
            let mut guards = ahash::HashSet::default();
            let entries: Vec<(u32, Coefficient)> = reference
                .iter()
                .enumerate()
                .map(|(i, (column, c))| {
                    (*column, if i == 0 { exact_rational(c) } else { exact_rational_with_guards(c, &mut guards) })
                })
                .collect();
            assert!(!guards.contains(&poly("d - 999")) || len == 1);
            for spread in [&serial as Parallel<'_>, &four] {
                assert_eq!(canonical_row(row(), true, spread), (entries.clone(), guards.clone()), "{len} entries");
                let (plain, none) = canonical_row(row(), false, spread);
                assert!(none.is_empty());
                assert_eq!(plain, reference.iter().map(|(column, c)| (*column, exact_rational(c))).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn rank1_check_rectangles_and_new_seed_count_cover_scalar_leaves_only() {
        let s_top = [true, true, true, false];
        let s_sub = [true, true, false, false];
        let s_full = [true, true, true, true];
        let sectors = [s_sub, s_top, s_full];
        let seeded = [true, true, true];
        let budgets = vec![(2, 0), (2, 0), (1, 0)];
        let index_of: HashMap<[bool; 4], usize> = sectors
            .iter()
            .enumerate()
            .map(|(i, &s)| (s, i))
            .collect();

        // Scalar leaf in `s_top` with 1 dot (`r == 0`) grows `s_top` and its
        // subsector `s_sub` to `(1, 1)` without touching unrelated `s_full`.
        let leaves = [[2, 1, 1, 0]];
        let (rects, grown) = rank1_check_rectangles(
            &sectors,
            &budgets,
            &index_of,
            &seeded,
            None,
            &leaves,
            usize::MAX,
        );
        assert_eq!(rects, vec![(1, 1), (1, 1), (1, 0)]);
        assert_eq!(grown, [0, 1].into_iter().collect());

        // `new_seed_count` matches materialized `seeds` exactly across `rd < pd`,
        // `rd > pd`, and `lines == N`.
        let previous: Vec<Option<(usize, usize)>> = budgets.iter().map(|&b| Some(b)).collect();
        assert_eq!(
            new_seed_count(&sectors, &rects, &budgets, &seeded),
            seeds(&sectors, &rects, Some(&previous), &seeded).len() as u128
        );
        let full_rects = vec![(3, 1), (1, 1), (2, 1)];
        assert_eq!(
            new_seed_count(&sectors, &full_rects, &budgets, &seeded),
            seeds(&sectors, &full_rects, Some(&previous), &seeded).len() as u128
        );

        // Sectors that already have numerator seeds (`r >= 1`) add nothing.
        let ranked_budgets = vec![(2, 1), (2, 1), (1, 1)];
        let (r_rects, r_grown) = rank1_check_rectangles(
            &sectors,
            &ranked_budgets,
            &index_of,
            &seeded,
            None,
            &leaves,
            usize::MAX,
        );
        assert_eq!(r_rects, ranked_budgets);
        assert!(r_grown.is_empty());

        // A mixed box (rank bound 1 in one sector only, Review D5 M-1) gets
        // no rank-1 check, even for the scalar sectors' leaves.
        let mixed_budgets = vec![(2, 0), (2, 0), (1, 1)];
        let (m_rects, m_grown) = rank1_check_rectangles(
            &sectors,
            &mixed_budgets,
            &index_of,
            &seeded,
            None,
            &leaves,
            usize::MAX,
        );
        assert_eq!(m_rects, mixed_budgets);
        assert!(m_grown.is_empty());

        // `max_dots` cap bounds the checked dots cleanly.
        let deep_leaf = [[5, 1, 1, 0]];
        let deep_budgets = vec![(4, 0), (4, 0), (1, 0)];
        let (capped, _) = rank1_check_rectangles(
            &sectors,
            &deep_budgets,
            &index_of,
            &seeded,
            None,
            &deep_leaf,
            2,
        );
        assert_eq!(capped, vec![(2, 1), (2, 1), (1, 0)]);
    }

    // -----------------------------------------------------------------------
    // E2a: box shaping, widening with routes, and the masters check's
    // discipline.

    /// `per_sector` boxes bound each sector by the targets above it: a
    /// sector below a dotted target and a ranked one takes the most of both,
    /// one below the dotted target alone its dots and no rank; the margins
    /// add to every sector, and routes raise a representative to its routed
    /// sector's bounds as [`propagate`] does. The box is smaller than the box
    /// with every target's bounds in every sector.
    #[test]
    fn tight_budgets_bound_each_sector_by_the_targets_above_it() {
        let dotted = [2i16, 1, 0, 0];
        let ranked = [1i16, 0, 1, -2];
        let sectors = sectors(&[dotted, ranked], &[[false; 4]]);
        assert_eq!(sectors.len(), 5);
        let index = |s: [bool; 4]| sectors.iter().position(|x| *x == s).expect("a sector");
        let top_a = [true, true, false, false];
        let top_b = [true, false, true, false];
        let (line_a, line_b, line_c) = ([true, false, false, false], [false, true, false, false], [false, false, true, false]);
        let budgets = tight_budgets(&sectors, &[dotted, ranked], (0, 0), None);
        assert_eq!(budgets[index(top_a)], (1, 0));
        assert_eq!(budgets[index(line_b)], (1, 0));
        assert_eq!(budgets[index(line_a)], (1, 2));
        assert_eq!(budgets[index(top_b)], (0, 2));
        assert_eq!(budgets[index(line_c)], (0, 2));
        let margins = tight_budgets(&sectors, &[dotted, ranked], (1, 1), None);
        assert!(margins.iter().zip(&budgets).all(|(m, b)| *m == (b.0 + 1, b.1 + 1)), "{margins:?}");
        let seeded = vec![true; sectors.len()];
        let uniform = vec![(1, 2); sectors.len()];
        assert!(seed_count(&sectors, &budgets, &seeded) < seed_count(&sectors, &uniform, &seeded));
        // `line_b` routed onto `line_c`: `line_c` takes `line_b`'s dots.
        let route = |_: &[i16; 4], _: &IntegralOrder<4>| -> Option<Vec<([i16; 4], Coefficient)>> { None };
        let routes = Routes {
            representative: HashMap::from([(line_b, line_c)]),
            route: &route,
            identity: [0; 32],
        };
        let routed = tight_budgets(&sectors, &[dotted, ranked], (0, 0), Some(&routes));
        assert_eq!(routed[index(line_c)], (1, 2));
        assert_eq!(routed[index(line_b)], (1, 0));
        let mut by_hand = budgets.clone();
        propagate(&sectors, &mut by_hand, &routes.representative);
        assert_eq!(routed, by_hand);
    }

    /// A `per_sector` widening grows the sectors of its leaves and their
    /// subsectors, each to one dot (rank) beyond its leaf, and, routed, the
    /// representatives of the grown routed sectors too, which need not lie
    /// below the leaf (`D0434::part0`): counted so, the box the widening
    /// counts is the box the next round eliminates, whose bounds the loop
    /// propagates again.
    #[test]
    fn a_routed_widening_raises_the_representatives_of_the_sectors_it_grows() {
        let leaf_sector = [true, true, false, false];
        let (left, routed, representative, above) =
            ([true, false, false, false], [false, true, false, false], [false, false, true, false], [false, false, true, true]);
        let sectors = vec![leaf_sector, left, routed, representative, above];
        let index_of: HashMap<[bool; 4], usize> = sectors.iter().enumerate().map(|(i, s)| (*s, i)).collect();
        let budgets: Budgets = vec![(1, 0), (1, 0), (1, 0), (0, 0), (0, 1)];
        // A leaf on the dots face of its sector.
        let leaf = [[2i16, 1, 0, 0]];
        let plain = widened_by_leaves(&sectors, &budgets, &index_of, leaf.iter(), None);
        assert_eq!(plain, vec![(2, 0), (2, 0), (2, 0), (0, 0), (0, 1)]);
        let route = |_: &[i16; 4], _: &IntegralOrder<4>| -> Option<Vec<([i16; 4], Coefficient)>> { None };
        let routes = Routes {
            representative: HashMap::from([(routed, representative)]),
            route: &route,
            identity: [2; 32],
        };
        let next = widened_by_leaves(&sectors, &budgets, &index_of, leaf.iter(), Some(&routes));
        assert_eq!(next, vec![(2, 0), (2, 0), (2, 0), (2, 0), (0, 1)]);
        let seeded: Vec<bool> = sectors.iter().map(|s| *s != routed).collect();
        assert!(seed_count(&sectors, &next, &seeded) > seed_count(&sectors, &plain, &seeded));
        // What the next round eliminates: its bounds propagated again.
        let mut eliminated = next.clone();
        propagate(&sectors, &mut eliminated, &routes.representative);
        assert_eq!(eliminated, next);
        let mut unrouted = plain.clone();
        propagate(&sectors, &mut unrouted, &routes.representative);
        assert_eq!(unrouted, next, "the count without routes is below the box eliminated");
        // A leaf inside its box and off its faces grows nothing; one beyond
        // the rank grows the rank.
        assert_eq!(widened_by_leaves(&sectors, &budgets, &index_of, [[1i16, 1, 0, 0]].iter(), None), budgets);
        let ranked = widened_by_leaves(&sectors, &budgets, &index_of, [[1i16, 1, 0, -1]].iter(), Some(&routes));
        assert_eq!(ranked, vec![(1, 2), (1, 2), (1, 2), (1, 2), (0, 1)]);
    }

    /// E5b, E6.4a: the L-shaped widening's rectangles ([`leaf_rectangles`]).
    /// A leaf on the dots face of its sector takes one dot beyond it at its
    /// own rank (not one rank above it), in its sector and their subsectors,
    /// inside the box [`widened_by_leaves`] grows them to (at the sectors'
    /// whole rank); a leaf on the rank face takes one rank beyond it at its
    /// own dots, and one beyond the rank bound one rank beyond it; leaves of
    /// one sector share the
    /// most of each axis; a sector above no leaf takes none; and a routed
    /// sector's rectangle goes to its representative and the
    /// representative's subsectors, as [`propagate`] carries bounds.
    #[test]
    fn leaf_rectangles_reach_one_dot_beyond_each_leaf_at_its_own_rank() {
        let leaf_sector = [true, true, false, false];
        let (left, routed, representative, above) =
            ([true, false, false, false], [false, true, false, false], [false, false, true, false], [false, false, true, true]);
        let sectors = vec![leaf_sector, left, routed, representative, above];
        let index_of: HashMap<[bool; 4], usize> = sectors.iter().enumerate().map(|(i, s)| (*s, i)).collect();
        let budgets: Budgets = vec![(1, 3), (1, 3), (1, 3), (0, 3), (0, 1)];
        let below = |r: (usize, usize)| vec![Some(r), Some(r), Some(r), None, None];
        let rectangles = |leaves: &[[i16; 4]], routes: Option<&Routes<'_, 4>>| {
            leaf_rectangles(&sectors, &budgets, &index_of, leaves.iter(), routes)
        };
        // On the dots face of its sector, at rank 0: one dot beyond, rank 0.
        let dotted = [2i16, 1, 0, 0];
        assert_eq!(rectangles(&[dotted], None), below((2, 0)));
        let full = widened_by_leaves(&sectors, &budgets, &index_of, [dotted].iter(), None);
        assert_eq!(full, vec![(2, 3), (2, 3), (2, 3), (0, 3), (0, 1)]);
        // On the rank face, inside the dots: one rank beyond, at its dots.
        let ranked = [1i16, 1, -2, -1];
        assert_eq!(rectangles(&[ranked], None), below((0, 4)));
        // Both leaves: the most of each axis.
        assert_eq!(rectangles(&[dotted, ranked], None), below((2, 4)));
        // Beyond the rank bound.
        assert_eq!(rectangles(&[[1i16, 1, -4, 0]], None), below((0, 5)));
        // Inside the rank bound at rank 1: its own rank, not one above.
        assert_eq!(rectangles(&[[2i16, 1, -1, 0]], None), below((2, 1)));
        // `routed` onto `representative`: the representative takes the
        // routed sector's rectangle; `above` lies below neither.
        let route = |_: &[i16; 4], _: &IntegralOrder<4>| -> Option<Vec<([i16; 4], Coefficient)>> { None };
        let routes = Routes {
            representative: HashMap::from([(routed, representative)]),
            route: &route,
            identity: [3; 32],
        };
        assert_eq!(
            rectangles(&[dotted], Some(&routes)),
            vec![Some((2, 0)), Some((2, 0)), Some((2, 0)), Some((2, 0)), None]
        );
        // The rectangles' seeds beside the box lie inside the widened box.
        let seeded = vec![true; sectors.len()];
        let previous: Vec<Option<(usize, usize)>> = budgets.iter().map(|b| Some(*b)).collect();
        let bounds: Budgets = rectangles(&[dotted], None).iter().zip(&budgets).map(|(r, b)| r.unwrap_or(*b)).collect();
        let beside: HashSet<[i16; 4]> = seeds(&sectors, &bounds, Some(previous.as_slice()), &seeded).into_iter().collect();
        let widened: HashSet<[i16; 4]> = seeds(&sectors, &full, Some(previous.as_slice()), &seeded).into_iter().collect();
        assert!(!beside.is_empty() && beside.is_subset(&widened) && beside.len() < widened.len(), "{beside:?}");
        assert!(beside.iter().all(|s| weight(s).1 == 2 && weight(s).2 == 0), "{beside:?}");
    }

    /// E5b: a `per_sector` box whose widening (every sector below a leaf to
    /// the leaf's dots at the sector's whole rank, [`widened_by_leaves`]) is
    /// above `max_equations` takes leaf rectangles beside it
    /// ([`leaf_rectangles`]), its bounds kept, if fewer leaves then go to the
    /// level loop. On the sunrises the leaves outside a box below their dots
    /// are the family's dotted masters, which no rectangle reduces: with
    /// `masters` the rectangles check them (one dot above each, at its own
    /// rank), so they are kept as masters and none goes to the
    /// level loop. The call reduces as the closure does (so it keeps no
    /// reducible leaf as a master), keeps more masters than the call that
    /// never widens, and keeps the box with that call's held bounds, the
    /// rectangles' seeds beside them and no seed twice. Without `masters`
    /// as many leaves go to the level loop, and the rectangles are undone;
    /// so are rectangles judged no better (the test switch
    /// [`LEAF_RECTANGLES_UNTAKEN`]). Undone, the call reports and keeps the
    /// box (seeds, rows, entries, unknowns, pivots, rules and leaves) as the
    /// call that never widens does. Each call requests its targets only (so
    /// that the dotted masters lie outside its box, not on its face, where
    /// the `masters` check would check them) and is compared with the
    /// closure. Each run is at its own epsilon; of target sets on the two
    /// massive sunrises, the first whose rectangles are taken is tested (one
    /// must).
    #[test]
    fn leaf_rectangles_widen_a_box_the_equation_bound_holds_or_are_undone() {
        use crate::Integral;
        let options = |max_equations: usize, widenings: u8, masters: bool| EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings,
            max_equations,
            masters,
            per_sector: true,
            ..Default::default()
        };
        let number_after = |line: &str, prefix: &str| -> usize {
            let rest = &line[line.find(prefix).unwrap_or_else(|| panic!("{prefix:?} in {line}")) + prefix.len()..];
            rest.split(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
        };
        let number_before = |line: &str, suffix: &str| -> usize {
            let head = &line[..line.find(suffix).unwrap_or_else(|| panic!("{suffix:?} in {line}"))];
            head.rsplit(|c: char| !c.is_ascii_digit()).next().unwrap().parse().unwrap()
        };
        // The summary up to its timings: the box, its rules and its leaves.
        let shape = |round: &Round| round.summary().split("; elimination").next().unwrap_or_default().to_string();
        let kept = |round: &Round| {
            round
                .stages
                .iter()
                .filter_map(|s| s.strip_prefix("envelope: ")?.split_once(" leaves inside its box kept as masters")?.0.parse::<usize>().ok())
                .sum::<usize>()
        };
        let undone = |round: &Round| {
            round.stages.iter().any(|s| {
                s.starts_with("envelope: leaf rectangles not taken from ") && s.contains(", undone") && s.ends_with("; the box stands")
            })
        };
        let mut tested = 0;
        'families: for (f, family) in [level_sunrise(), rank1_sunrise()].iter().enumerate() {
            for (c, targets) in LEAF_RECTANGLE_CANDIDATES.iter().enumerate() {
                let targets: Vec<Integral> = targets.iter().map(|t| Integral(t.to_vec())).collect();
                let at = |k: i64| Rational::from((1, 3501 + 80 * f as i64 + 8 * c as i64 + k));
                let plain = targets_round(family, &targets, &at(0), options(3_000_000, 2, true));
                let Some(line) = plain.stages.iter().find(|s| s.starts_with("envelope widened from")) else {
                    continue;
                };
                let bound = number_after(line, "the next box has ") - 1;
                let taken = targets_round(family, &targets, &at(1), options(bound, 2, true));
                let Some(widened) = taken.stages.iter().find(|s| s.starts_with("envelope widened by leaf rectangles from ")) else {
                    continue;
                };
                assert!(
                    taken.stages.iter().any(|s| s.starts_with("envelope not widened from ")
                        && s.contains(&format!("above max_equations = {bound}"))),
                    "{:?}",
                    taken.stages
                );
                assert!(widened.contains(", its bounds kept: at "), "{widened}");
                let note = widened.split(" (after ").next().unwrap_or_default();
                let (before, after) = (number_before(note, " -> "), number_after(note, " -> "));
                let note_tail = &note[note.find(" of them checked by their rectangles; ").expect("the checked leaves")..];
                let (open, left) = (number_before(note_tail, " -> "), number_after(note_tail, " -> "));
                assert!(left < open, "{widened}");
                assert!(number_before(note, " of them checked by their rectangles") > 0 && before >= after, "{widened}");
                assert!(taken.summary().contains("; widened by leaf rectangles ("), "{}", taken.summary());
                let unwidened = targets_round(family, &targets, &at(2), options(bound, 0, true));
                assert!(kept(&taken) > kept(&unwidened), "{:?} against {:?}", taken.stages, unwidened.stages);
                let kept_box = taken.stored.last().expect("a kept box");
                let alone = unwidened.stored.last().expect("a kept box");
                assert_eq!((kept_box.held_dots, kept_box.held_rank), (alone.held_dots, alone.held_rank), "{kept_box:?} {alone:?}");
                assert!(kept_box.seeds > alone.seeds, "{kept_box:?} {alone:?}");
                assert!(taken.stored.iter().all(|s| s.seeds == s.distinct), "{:?}", taken.stored);
                // Judged no better: undone.
                LEAF_RECTANGLES_UNTAKEN.set(true);
                let faulted = targets_round(family, &targets, &at(3), options(bound, 2, true));
                LEAF_RECTANGLES_UNTAKEN.set(false);
                assert!(undone(&faulted), "{:?}", faulted.stages);
                assert!(!faulted.summary().contains("widened by leaf rectangles"), "{}", faulted.summary());
                assert_eq!(shape(&faulted), shape(&unwidened));
                assert_eq!(faulted.stored, unwidened.stored);
                assert_eq!(kept(&faulted), kept(&unwidened));
                // Without `masters` no leaf is checked: undone.
                let bare = targets_round(family, &targets, &at(4), options(bound, 2, false));
                let bare_alone = targets_round(family, &targets, &at(5), options(bound, 0, false));
                assert!(undone(&bare), "{:?}", bare.stages);
                assert_eq!(shape(&bare), shape(&bare_alone));
                assert_eq!(bare.stored, bare_alone.stored);
                tested += 1;
                break 'families;
            }
        }
        assert_eq!(tested, 1, "no target set takes leaf rectangles");
    }

    /// A `per_sector` round at `epsilon` requesting `targets` only, which
    /// must reduce them as the closure does.
    fn targets_round(family: &crate::IntegralFamily, targets: &[crate::Integral], epsilon: &Rational, options: EnvelopeOptions) -> Round {
        use crate::reduction::ReductionBackend as _;
        let closure = crate::RustRedBackend::default()
            .reduce_at_epsilon(family, targets, epsilon, &crate::RunContext::default())
            .unwrap();
        let round = envelope_round_options(family, targets, epsilon, options, false);
        assert_reduces_like(&closure, &round.reduction, targets);
        round
    }

    /// Target sets of [`leaf_rectangles_widen_a_box_the_equation_bound_holds_or_are_undone`].
    const LEAF_RECTANGLE_CANDIDATES: &[&[[i16; 5]]] = &[
        &[[1, 1, 1, -2, 0]],
        &[[1, 1, 1, -1, -1]],
        &[[1, 1, 1, -2, -1]],
        &[[1, 1, 1, -1, 0]],
    ];

    /// E5b: a `per_sector` box extending a state that holds seeds beside its
    /// bounds (a taken `masters` check's, kept with the box) adds only the
    /// seeds it lacks. In a store of the test's own, a smaller call keeps its
    /// box with its check's seeds and a larger call extends it: some of the
    /// larger box's seeds are held already (`HELD_SEEDS_SKIPPED`), no state
    /// offered for keeping holds a seed twice, and both reduce as the
    /// closure does.
    #[test]
    fn a_kept_state_is_extended_by_the_seeds_it_lacks_only() {
        use crate::Integral;
        let gram = vec![vec![Atom::num(7)]];
        let mut family = level_sunrise();
        family.propagators[2] = crate::Propagator::quadratic(&[1, 1], &[-1], Atom::num(23), &gram).unwrap();
        family.name = "envelope_held_seeds_sunrise".into();
        let small = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 2, 0, 0])];
        let large = [Integral(vec![3, 2, 1, 0, 0]), Integral(vec![2, 2, 2, 0, 0])];
        // Unwidened, the smaller box keeps its dotted masters on its face,
        // and its check's seeds (one dot above them) beside it.
        let options = EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings: 0,
            max_equations: 3_000_000,
            masters: true,
            per_sector: true,
            ..Default::default()
        };
        let epsilon = Rational::from((1, 3701));
        let (first, second, skipped) = kept::private(|| {
            HELD_SEEDS_SKIPPED.set(0);
            let first = closure_round_options(&family, &small, &epsilon, options.clone());
            let skipped = HELD_SEEDS_SKIPPED.get();
            let second = closure_round_options(&family, &large, &epsilon, options.clone());
            (first, second, HELD_SEEDS_SKIPPED.get() - skipped)
        });
        assert!(
            second.stages.iter().any(|s| s.starts_with("envelope: extending a box kept from an earlier call (")),
            "{:?}",
            second.stages
        );
        assert!(skipped > 0, "the larger box met none of the seeds the kept state holds: {:?} then {:?}", first.stages, second.stages);
        for round in [&first, &second] {
            assert!(round.stored.iter().all(|s| s.seeds == s.distinct), "{:?}", round.stored);
        }
    }

    /// E10 (D0434): a smaller call after a larger one in a store of the
    /// test's own. Where the F_p reconstruction may take boxes of the larger
    /// box's pivots (here every box, [`reconstruct::TEST_KEPT_BOX_PIVOTS`]),
    /// the larger kept box, at least twice the smaller call's own box, is
    /// declined: the call builds its own box, says so, and reduces as the
    /// closure does; the box stays kept, and the same call with the
    /// reconstruction's threshold for these small boxes extends it.
    #[test]
    fn an_oversized_kept_box_is_declined_where_the_reconstruction_would_pass_over_it() {
        use crate::Integral;
        let gram = vec![vec![Atom::num(7)]];
        let mut family = level_sunrise();
        family.propagators[2] = crate::Propagator::quadratic(&[1, 1], &[-1], Atom::num(29), &gram).unwrap();
        family.name = "envelope_oversized_kept_sunrise".into();
        let large = [Integral(vec![3, 2, 1, 0, 0]), Integral(vec![2, 2, 2, 0, 0])];
        let small = [Integral(vec![2, 1, 1, 0, 0])];
        let options = EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings: 0,
            max_equations: 3_000_000,
            masters: true,
            per_sector: true,
            ..Default::default()
        };
        let epsilon = Rational::from((1, 3709));
        let extending = |stages: &[String]| stages.iter().any(|s| s.starts_with("envelope: extending a box kept from an earlier call ("));
        let declining = |stages: &[String]| {
            stages.iter().find(|s| s.starts_with("envelope: declined a box kept from an earlier call (")).cloned()
        };
        let (first, declined, extended) = kept::private(|| {
            let first = closure_round_options(&family, &large, &epsilon, options.clone());
            reconstruct::TEST_KEPT_BOX_PIVOTS.set(Some(0));
            let declined = closure_round_options(&family, &small, &epsilon, options.clone());
            reconstruct::TEST_KEPT_BOX_PIVOTS.set(None);
            let extended = closure_round_options(&family, &small, &epsilon, options.clone());
            (first, declined, extended)
        });
        let line = declining(&declined.stages).unwrap_or_else(|| panic!("{:?} then {:?}", first.stages, declined.stages));
        assert!(line.contains("at least 2x this call's own box of "), "{line}");
        assert!(!extending(&declined.stages), "{:?}", declined.stages);
        assert!(extending(&extended.stages), "{:?}", extended.stages);
        assert!(declining(&extended.stages).is_none(), "{:?}", extended.stages);
    }

    /// `D0434::part0`'s rank outlier: one rank-4 target of 711 raises its
    /// box from 264,200 equations to 724,325, and is left to the level loop.
    /// A top-rank tier is left only if it (with the tiers left before) is a
    /// small minority, some target remains, and the box without it is at
    /// most half a box of 400,000 equations or more, or fits `max_equations`
    /// where the box with it does not; tier by tier, never below rank 2.
    #[test]
    fn rank_outliers_are_a_few_top_rank_targets_that_much_enlarge_the_box() {
        // The default limits (8 targets or 20 per mille, 400,000 equations).
        let limits = |max_equations: usize| EnvelopeOptions { max_equations, ..Default::default() };
        let target = |rank: i16| [1i16, -rank];
        let with = |counts: &[(i16, usize)]| -> Vec<[i16; 2]> {
            counts.iter().flat_map(|&(rank, n)| std::iter::repeat_n(target(rank), n)).collect()
        };
        // Box sizes by the top rank.
        let sizes = |four: u128, three: u128, two: u128| {
            move |targets: &[[i16; 2]]| match targets.iter().map(|t| weight(t).2).max().unwrap_or(0) {
                4 => four,
                3 => three,
                2 => two,
                _ => 1_000,
            }
        };
        let d0434 = with(&[(0, 189), (1, 343), (2, 155), (3, 23), (4, 1)]);
        let split = rank_outliers(&d0434, &sizes(724_325, 264_200, 100_000), &limits(3_000_000)).expect("the rank-4 target is left");
        // The rank-3 tier (23 targets) is no small minority of 710: kept.
        assert_eq!(split.left, vec![target(4)]);
        assert_eq!(split.kept.len(), 710);
        assert_eq!((split.full, split.equations), (724_325, 264_200));
        // A box of its own is the whole rank-4 box again.
        assert_eq!(split.alone, 724_325);
        // A box below 400,000 equations keeps its outlier, unless it exceeds
        // `max_equations` and the box without the outlier fits.
        assert!(rank_outliers(&d0434, &sizes(300_000, 100_000, 50_000), &limits(3_000_000)).is_none());
        let fits = rank_outliers(&d0434, &sizes(300_000, 100_000, 50_000), &limits(200_000)).expect("the box without it fits");
        assert_eq!(fits.left, vec![target(4)]);
        // A box less than halved keeps it.
        assert!(rank_outliers(&d0434, &sizes(500_000, 300_000, 100_000), &limits(3_000_000)).is_none());
        // At most 8 targets (or 2% of them) are left.
        let eight = with(&[(0, 92), (4, 8)]);
        assert_eq!(rank_outliers(&eight, &sizes(724_325, 264_200, 100_000), &limits(3_000_000)).expect("8 of 100").left.len(), 8);
        let nine = with(&[(0, 91), (4, 9)]);
        assert!(rank_outliers(&nine, &sizes(724_325, 264_200, 100_000), &limits(3_000_000)).is_none());
        let share = with(&[(0, 991), (4, 9)]);
        assert_eq!(rank_outliers(&share, &sizes(724_325, 264_200, 100_000), &limits(3_000_000)).expect("9 of 1000").left.len(), 9);
        // Tier by tier: rank 4 halves 2,000,000, rank 3 halves 900,000, and
        // the rank-2 tier stays, its box (300,000) being small.
        let tiers = with(&[(0, 100), (2, 3), (3, 2), (4, 1)]);
        let split = rank_outliers(&tiers, &sizes(2_000_000, 900_000, 300_000), &limits(3_000_000)).expect("two tiers");
        assert_eq!(split.left, vec![target(4), target(3), target(3)]);
        assert_eq!(split.equations, 300_000);
        // Never a rank-1 tier, nor every target.
        let scalar = with(&[(0, 100), (1, 1)]);
        assert!(rank_outliers(&scalar, &|_: &[[i16; 2]]| 10_000_000, &limits(3_000_000)).is_none());
        let one_tier = with(&[(4, 3)]);
        assert!(rank_outliers(&one_tier, &sizes(724_325, 264_200, 100_000), &limits(1)).is_none());
        // Review E2a M3: the limits are options. None is left at 0 targets
        // and 0 per mille; a smaller `outlier_equations` sheds the outlier
        // of a smaller box; only other values than the defaults enter the
        // identity.
        let off = EnvelopeOptions { outlier_targets: 0, outlier_per_mille: 0, ..limits(3_000_000) };
        assert!(rank_outliers(&d0434, &sizes(724_325, 264_200, 100_000), &off).is_none());
        let small = EnvelopeOptions { outlier_equations: 300_000, ..limits(3_000_000) };
        let split = rank_outliers(&d0434, &sizes(300_000, 100_000, 50_000), &small).expect("it halves 300,000");
        assert_eq!(split.left, vec![target(4)]);
        assert_eq!(limits(3_000_000).identity_tag(), "envelope-v1=1,0,0,3000000");
        assert_eq!(small.identity_tag(), "envelope-v1=1,0,0,3000000,outliers=8,20,300000");
    }

    /// Two states hold the same box: columns, seeds, pivots, origins, route
    /// rows and counters.
    fn assert_same_state<const N: usize>(a: &IncrementalEnvelope<N>, b: &IncrementalEnvelope<N>) {
        let ids = |s: &IncrementalEnvelope<N>| {
            let mut ids: Vec<([i16; N], u32)> = s.ids.iter().map(|(k, v)| (*k, *v)).collect();
            ids.sort_unstable();
            ids
        };
        let routes = |s: &IncrementalEnvelope<N>| s.routes.iter().map(|r| r.terms.clone()).collect::<Vec<_>>();
        let route_of = |s: &IncrementalEnvelope<N>| {
            let mut route_of: Vec<([i16; N], Option<u32>)> = s.route_of.iter().map(|(k, v)| (*k, *v)).collect();
            route_of.sort_unstable();
            route_of
        };
        assert_eq!(a.keys, b.keys);
        assert_eq!(ids(a), ids(b));
        assert_eq!(a.seeds, b.seeds);
        assert_eq!(a.table.rows(), b.table.rows());
        assert_eq!((a.table.count, a.table.entries), (b.table.count, b.table.entries));
        assert_eq!(a.origin, b.origin);
        assert_eq!(a.row_of_pivot, b.row_of_pivot);
        assert_eq!(a.born, b.born);
        assert_eq!((a.extensions, a.rows, a.entries), (b.extensions, b.rows, b.entries));
        assert_eq!(routes(a), routes(b));
        assert_eq!(route_of(a), route_of(b));
    }

    /// E2a: an extension rolled back ([`IncrementalEnvelope::rollback`])
    /// leaves exactly the state it extended, with the pivots, seeds, route
    /// rows and columns it added gone, and extending that state again gives
    /// what extending the state before gave; with symmetry routes too, whose
    /// routed integrals met by the extension only are routed again.
    #[test]
    fn a_rolled_back_extension_leaves_the_state_it_extended() {
        let family = level_sunrise().convert_at_epsilon(Some(&Rational::from((1, 2701)))).unwrap().family;
        let sources = SourceSystem::<5>::from_family_with_lorentz(&family, false).unwrap();
        let targets = [[2i16, 1, 1, 0, 0], [1, 1, 1, -1, 0], [2, 1, 0, 0, 0]];
        let zero = vec![[false; 5]];
        let sectors = sectors(&targets, &zero);
        let orders: HashMap<[bool; 5], IntegralOrder<5>> =
            sectors.iter().map(|s| (*s, IntegralOrder::new(*s, [false; 5]))).collect();
        let pool = pool4();
        let threads = |n: usize, f: &(dyn Fn(usize) + Sync)| {
            use rayon::prelude::*;
            pool.install(|| (0..n).into_par_iter().for_each(f));
        };
        // Structural routes (no terms) of one two-line sector onto another.
        let route = |_: &[i16; 5], _: &IntegralOrder<5>| -> Option<Vec<([i16; 5], Coefficient)>> { Some(Vec::new()) };
        let routes = Routes {
            representative: HashMap::from([([false, true, true, false, false], [true, false, true, false, false])]),
            route: &route,
            identity: [1; 32],
        };
        for routed in [false, true] {
            let seeded: Vec<bool> = sectors
                .iter()
                .map(|s| !routed || !routes.representative.contains_key(s))
                .collect();
            let context = |max_routes: usize| Context {
                sources: &sources,
                rows: Rows {
                    templates: templates(&sources),
                    indices: *sources.index_variables(),
                    sectors: sectors.iter().copied().collect(),
                    zero: zero.iter().copied().collect(),
                },
                orders: &orders,
                check: &|| Ok(()),
                parallel: &threads,
                workers: 4,
                govern: &no_govern,
                routes: routed.then_some(&routes),
                max_routes,
                cutoff: None,
                parallel_rows: PARALLEL_ROWS,
                stage: &|_| Ok(()),
            };
            let cx = context(1_000_000);
            let first = seeds(&sectors, &vec![(1, 1); sectors.len()], None, &seeded);
            let previous = vec![Some((1, 1)); sectors.len()];
            let check = seeds(&sectors, &vec![(2, 1); sectors.len()], Some(&previous), &seeded);
            let mut state = IncrementalEnvelope::new(point(&sources));
            state.extend(&cx, first, &[]).unwrap().unwrap();
            let before = state.clone();
            let held = state.bytes();
            let mark = state.mark();
            state.extend(&cx, check.clone(), &[]).unwrap().unwrap();
            assert!(state.unknowns() > before.unknowns(), "the extension adds columns");
            assert!(state.table.count > before.table.count, "the extension adds pivots");
            assert_eq!(routed, state.routes.len() > before.routes.len(), "the extension adds route rows if routed");
            assert!(state.bytes() > held);
            state.rollback(mark);
            assert_same_state(&state, &before);
            // Review E2a L4: the capacity the extension grew is released.
            assert!(state.bytes() <= held, "{} bytes held after the rollback, {held} before the extension", state.bytes());
            // Review E2a L1: an extension that declines (routed: its routes
            // outgrow `max_routes`) has added seeds and routes, and is undone
            // alike.
            if routed {
                let mark = state.mark();
                let declined = state.extend(&context(before.routes.len()), check.clone(), &[]).unwrap();
                assert!(declined.unwrap_err().contains("symmetry routes"));
                assert!(state.seeds.len() > before.seeds.len() && state.routes.len() > before.routes.len());
                state.rollback(mark);
                assert_same_state(&state, &before);
                assert!(state.bytes() <= held);
            }
            let mut again = before.clone();
            again.extend(&cx, check.clone(), &[]).unwrap().unwrap();
            state.extend(&cx, check, &[]).unwrap().unwrap();
            assert_same_state(&state, &again);
        }
    }

    /// A `per_sector` `masters` round at `epsilon` over the targets and the
    /// closure's leaves of them, which must reduce as the closure does.
    fn closure_round(family: &crate::IntegralFamily, targets: &[crate::Integral], masters: bool, epsilon: &Rational) -> Round {
        let options = EnvelopeOptions {
            dots: 0,
            rank: 0,
            widenings: 2,
            max_equations: 3_000_000,
            masters,
            per_sector: true,
            ..Default::default()
        };
        closure_round_options(family, targets, epsilon, options)
    }

    /// [`closure_round`] with the envelope's options given whole.
    fn closure_round_options(family: &crate::IntegralFamily, targets: &[crate::Integral], epsilon: &Rational, options: EnvelopeOptions) -> Round {
        use crate::reduction::ReductionBackend as _;
        let closure = crate::RustRedBackend::default()
            .reduce_at_epsilon(family, targets, epsilon, &crate::RunContext::default())
            .unwrap();
        let mut requested = targets.to_vec();
        for target in targets {
            for leaf in closure.expand(target).unwrap().into_keys() {
                if !requested.contains(&leaf) {
                    requested.push(leaf);
                }
            }
        }
        let round = envelope_round_options(family, &requested, epsilon, options, false);
        assert_reduces_like(&closure, &round.reduction, targets);
        round
    }

    /// E2a: a `per_sector` `masters` check that is not taken (the test switch
    /// [`UNTAKEN`], as for a check that leaves more leaves outside its box
    /// than the box before it, `D2603::part0`) is undone. The call says so,
    /// reduces as the closure does, and keeps for later calls the box before
    /// the check, as a call without `masters` does: the check's seeds,
    /// which the taken check keeps, are gone, and the box it reports and
    /// keeps (seeds, sectors, equations, entries, unknowns, pivots, seed and
    /// held rank) is that of the call without `masters` (Review E2a L5: the
    /// rollback leaves no row, pivot or column of the check). Of target sets on the two
    /// massive sunrises, the first whose check adds seeds to its box is
    /// tested (one must). Each run is at its own epsilon, so no call meets
    /// another's kept box.
    #[test]
    fn an_untaken_masters_check_is_undone_and_its_box_kept_without_it() {
        let seeds = |round: &Round| round.stored.last().expect("a kept box").seeds;
        let mut candidates: Vec<Vec<[i16; 5]>> = vec![
            vec![[2, 2, 1, 0, 0], [3, 1, 1, 0, 0]],
            vec![[2, 1, 1, 0, 0], [1, 1, 1, -1, 0]],
            vec![[2, 1, 1, 0, 0], [1, 2, 1, 0, 0], [1, 1, 2, 0, 0]],
        ];
        for dots in [[1, 1, 1], [2, 1, 1], [1, 2, 1], [1, 1, 2], [2, 2, 1], [3, 1, 1]] {
            for numerator in [0, -1] {
                candidates.push(vec![[dots[0], dots[1], dots[2], numerator, 0]]);
            }
        }
        let mut tried = Vec::new();
        let mut tested = 0;
        'families: for (f, family) in [rank1_sunrise(), level_sunrise()].iter().enumerate() {
            for (n, candidate) in candidates.iter().enumerate() {
                let targets: Vec<crate::Integral> = candidate.iter().map(|t| crate::Integral(t.to_vec())).collect();
                let at = |k: i64| Rational::from((1, 3001 + 4 * (n + f * candidates.len()) as i64 + k));
                let taken = closure_round(family, &targets, true, &at(0));
                let plain = closure_round(family, &targets, false, &at(1));
                assert!(!taken.stages.iter().any(|s| s.contains("masters check not taken")), "{:?}", taken.stages);
                tried.push((f, candidate.clone(), seeds(&taken), seeds(&plain)));
                if seeds(&taken) <= seeds(&plain) {
                    continue;
                }
                UNTAKEN.set(Some(Untaken::Check));
                let untaken = closure_round(family, &targets, true, &at(2));
                UNTAKEN.set(None);
                assert!(
                    untaken.stages.iter().any(|s| s.starts_with("envelope: masters check not taken")),
                    "{:?}",
                    untaken.stages
                );
                assert!(untaken.summary().contains("masters check not taken"), "{}", untaken.summary());
                assert_eq!(seeds(&untaken), seeds(&plain), "{candidate:?}: {:?}", untaken.stages);
                let stored = |round: &Round| round.stored.last().map(|s| (s.seed_rank, s.held_rank, s.seeds));
                assert_eq!(stored(&untaken), stored(&plain), "{candidate:?}");
                // `N targets, S seeds over M sectors, E equations (X entries),
                // U unknowns, P pivots`
                let box_of = |round: &Round| {
                    let summary = round.summary();
                    let at = summary.find(" targets, ").expect("a box");
                    summary[at..at + summary[at..].find("; ").expect("a box")].to_string()
                };
                assert_eq!(box_of(&untaken), box_of(&plain), "{candidate:?}: {}", untaken.summary());
                assert_ne!(box_of(&taken), box_of(&plain), "{candidate:?}: {}", taken.summary());
                tested += 1;
                break 'families;
            }
        }
        assert_eq!(tested, 1, "no candidate's check adds seeds (family, targets, seeds with and without): {tried:?}");
    }

    /// An untaken `masters` check keeps as masters only leaves before it
    /// that its dot check and a taken rank-1 check both leave. On the rank-1
    /// sunrise, the dot check of `[2, 2, 1, 0, 0]` and `[3, 1, 1, 0, 0]` adds
    /// no seed to the box (its seeds lie in it), so its leaves are the 8
    /// before it, and the rank-1 check reduces `[3, 1, 1, 0, 0]` (the taken
    /// call reduces onto the 7 masters). Not taken (`UNTAKEN`), the call
    /// kept all 8 as masters, `[3, 1, 1, 0, 0]` among them; it now keeps the
    /// 7 and leaves `[3, 1, 1, 0, 0]` to the level loop. (Searched alone
    /// there at the default depth, as the closure searches it, it stays a
    /// residual, so this call does not reduce as the closure does.)
    #[test]
    fn an_untaken_check_keeps_no_leaf_its_rank1_check_reduces() {
        let targets = [crate::Integral(vec![2, 2, 1, 0, 0]), crate::Integral(vec![3, 1, 1, 0, 0])];
        let taken = closure_round(&rank1_sunrise(), &targets, true, &Rational::from((1, 3301)));
        let plain = closure_round(&rank1_sunrise(), &targets, false, &Rational::from((1, 3303)));
        let seeds = |round: &Round| round.stored.last().expect("a kept box").seeds;
        assert_eq!(seeds(&taken), seeds(&plain), "the dot check adds no seed: {:?}", taken.stages);
        assert!(taken.summary().contains("; 7 leaves with a nonzero coefficient"), "{}", taken.summary());
        assert!(plain.summary().contains("; 8 leaves with a nonzero coefficient"), "{}", plain.summary());
        // The closure's leaves too, as `closure_round` requests them.
        let requested: Vec<crate::Integral> = [vec![2, 2, 1, 0, 0], vec![3, 1, 1, 0, 0], vec![1, 0, 1, 0, 0], vec![1, 1, 0, 0, 0], vec![1, 1, 1, 0, 0], vec![1, 1, 2, 0, 0], vec![1, 2, 1, 0, 0], vec![2, 1, 1, 0, 0]]
            .into_iter()
            .map(crate::Integral)
            .collect();
        UNTAKEN.set(Some(Untaken::Check));
        let untaken = envelope_round_with(&rank1_sunrise(), &requested, 0, &Rational::from((1, 3305)), true, false);
        UNTAKEN.set(None);
        let line = untaken
            .stages
            .iter()
            .find(|s| s.starts_with("envelope: masters check not taken"))
            .unwrap_or_else(|| panic!("{:?}", untaken.stages));
        assert!(line.ends_with("; the check is undone, and 7 of the 8 leaves before it are kept as masters"), "{line}");
    }

    /// E2a: when a taken rank-1 check declines in its formation, the dot
    /// check is judged alone (the test switch [`UNTAKEN`] not taking it
    /// then), and not taken it is undone like any other: the call reduces
    /// onto the leaves a call whose check is not taken at all reduces onto,
    /// and keeps the box before the check, without the seeds the dot check
    /// keeps when taken alone. Of a few target sets, the first whose rank-1
    /// copy is taken and whose dot check adds seeds is tested (one must).
    #[test]
    fn a_dot_check_judged_alone_after_a_declined_rank1_check_is_undone() {
        let sunrise = rank1_sunrise();
        let seeds = |round: &Round| round.stored.last().expect("a kept box").seeds;
        let candidates: [&[[i16; 5]]; 4] = [
            &[[2, 2, 1, 0, 0], [3, 1, 1, 0, 0]],
            &[[2, 1, 1, 0, 0], [1, 1, 1, 0, 0]],
            &[[1, 1, 1, 0, 0]],
            &[[2, 1, 1, 0, 0], [1, 2, 1, 0, 0], [1, 1, 2, 0, 0]],
        ];
        let mut tested = 0;
        for (n, candidate) in candidates.iter().enumerate() {
            let first: Vec<crate::Integral> = candidate.iter().map(|t| crate::Integral(t.to_vec())).collect();
            let leaves = |round: &Round| -> Vec<BTreeSet<crate::Integral>> {
                first.iter().map(|target| round.of(target).into_keys().collect()).collect()
            };
            let at = |k: i64| Rational::from((1, 211 + 10 * n as i64 + k));
            RANK1_ORDER.set(Some(Rank1Order::Standard));
            RANK1_FAULT.set(Some(Rank1Fault::Formation));
            let declined = envelope_round_at(&sunrise, &first, 0, &at(0));
            UNTAKEN.set(Some(Untaken::DotCheckAlone));
            let alone = envelope_round_at(&sunrise, &first, 0, &at(1));
            RANK1_FAULT.set(None);
            UNTAKEN.set(Some(Untaken::Check));
            let undone = envelope_round_at(&sunrise, &first, 0, &at(2));
            UNTAKEN.set(None);
            RANK1_ORDER.set(None);
            let plain = envelope_round_with(&sunrise, &first, 0, &at(3), false, false);
            let copy_taken = |round: &Round| {
                round.summary().contains(", taken, but its formation declined (a test fault); the dot check stands")
            };
            if !copy_taken(&declined) || seeds(&declined) <= seeds(&plain) {
                continue;
            }
            assert!(copy_taken(&alone), "{}", alone.summary());
            assert!(alone.stages.iter().any(|s| s.starts_with("envelope: masters check not taken")), "{:?}", alone.stages);
            assert_eq!(leaves(&alone), leaves(&undone), "{candidate:?}: {:?}", alone.stages);
            assert_eq!(seeds(&alone), seeds(&plain), "{candidate:?}: {:?}", alone.stages);
            assert_eq!(seeds(&undone), seeds(&plain), "{candidate:?}: {:?}", undone.stages);
            tested += 1;
            break;
        }
        assert_eq!(tested, 1, "no candidate's rank-1 copy is taken with a dot check that adds seeds");
    }

    /// Review E2a L1: a `per_sector` widening or masters check whose
    /// extension declines (the test switch [`EXTEND_FAULT`], as when its
    /// routes outgrow `max_routes`, which the rolled-back extension test
    /// exercises) is undone and the box before it stands: the call says so
    /// instead of declining the envelope, reduces as the closure does and
    /// keeps the box before it for later calls; a declined check verifies
    /// no master, so no leaf is kept without a sector search. Every
    /// extension after the first box is faulted in turn, on the sunrises'
    /// targets whose dotted masters lie on their box's face (one widening,
    /// then the check).
    #[test]
    fn a_declined_widening_or_check_leaves_the_box_before_it_standing() {
        let seeds = |round: &Round| round.stored.last().expect("a kept box").seeds;
        let kept_masters = |round: &Round| {
            round.stages.iter().any(|s| s.contains("leaves inside its box kept as masters without a sector search"))
        };
        let targets = [crate::Integral(vec![2, 1, 1, 0, 0]), crate::Integral(vec![1, 1, 1, -1, 0])];
        let (mut widenings, mut checks) = (0, 0);
        for (f, family) in [level_sunrise(), rank1_sunrise()].iter().enumerate() {
            let at = |k: i64| Rational::from((1, 3301 + 10 * f as i64 + k));
            let plain = closure_round(family, &targets, true, &at(0));
            let widened = plain.stages.iter().filter(|s| s.starts_with("envelope widened")).count();
            let check = plain.stages.iter().any(|s| s.starts_with("envelope: checking its"));
            for round in 1..=widened + usize::from(check) {
                EXTEND_FAULT.set(Some(round));
                let faulted = closure_round(family, &targets, true, &at(round as i64));
                EXTEND_FAULT.set(None);
                let what = if round <= widened { "widening" } else { "masters check" };
                let note = format!("envelope: {what} not taken: a test fault; the box with dots <= ");
                assert!(faulted.stages.iter().any(|s| s.starts_with(&note)), "{round}: {:?}", faulted.stages);
                assert!(!faulted.stages.iter().any(|s| s.starts_with("envelope declined")), "{round}: {:?}", faulted.stages);
                if round <= widened {
                    // The box before the widening is kept: fewer seeds.
                    assert!(seeds(&faulted) < seeds(&plain), "{round}: {:?}", faulted.stored);
                    widenings += 1;
                } else {
                    assert_eq!(seeds(&faulted), seeds(&closure_round(family, &targets, false, &at(9))), "{:?}", faulted.stages);
                    assert!(!kept_masters(&faulted), "{:?}", faulted.stages);
                    checks += 1;
                }
            }
        }
        assert!(widenings > 0 && checks > 0, "{widenings} widenings and {checks} checks faulted");
    }

    /// Review E3 M2, L2: the escape faults on a rank-first state a call took
    /// with its box. In a store of the test's own (so that the second call
    /// takes what the first kept, whatever other tests do), a call keeps the
    /// sunrise's box and rank-first state; the same call again extends that
    /// state, and a new leaf the dot check does not reach (`Escape`, a
    /// face leaf, an unchecked inside leaf) is not taken: the dot check
    /// stands and keeps `[3, 1, 1, 0, 0]`, as on a new state.
    #[test]
    fn escapes_on_a_kept_rank_first_state_leave_the_dot_check_standing() {
        let sunrise = rank1_sunrise();
        let fake = crate::Integral(vec![3, 1, 1, 0, 0]);
        let first = [crate::Integral(vec![2, 2, 1, 0, 0]), fake.clone()];
        let not_taken = ", not taken: 1 leaves the dot check does not reach would go to a sector search, e.g. [";
        for (fault, denominator) in [(Rank1Fault::Escape, 307), (Rank1Fault::EscapeFace, 311), (Rank1Fault::EscapeUnchecked, 313)] {
            let epsilon = Rational::from((1, denominator));
            RANK1_ORDER.set(Some(Rank1Order::RankFirst));
            let (plain, faulted) = kept::private(|| {
                let plain = envelope_round_at(&sunrise, &first, 0, &epsilon);
                RANK1_FAULT.set(Some(fault));
                let faulted = envelope_round_at(&sunrise, &first, 0, &epsilon);
                RANK1_FAULT.set(None);
                (plain, faulted)
            });
            RANK1_ORDER.set(None);
            assert!(plain.summary().contains("), taken"), "{fault:?}: {}", plain.summary());
            let reused = faulted
                .stages
                .iter()
                .filter(|s| s.contains("; extending a rank-first state kept from an earlier call ("))
                .collect::<Vec<_>>();
            assert!(!reused.is_empty(), "{fault:?}: {:?}", faulted.stages);
            assert!(reused.iter().all(|s| s.contains(not_taken)), "{fault:?}: {reused:?}");
            faulted.assert_keeps_scalar_boxes();
            assert!(faulted.of(&fake).contains_key(&fake), "{fault:?}: {:?}", faulted.stages);
            assert_eq!(faulted.rank_first_stored, 0, "{fault:?}: a rank-first state not taken is not kept");
        }
    }

    /// Review E3 M2, L2: a rank-first state is kept rolled back to before
    /// its check's dot seeds, so that it holds one call's box and rank-1
    /// seeds and no more, whatever earlier calls added. Five alternating
    /// calls (as `alternating_master_checks_never_creep_the_kept_bounds`) in
    /// a store of the test's own: every rank-first state offered for
    /// keeping holds at most the seeds of its box and its call's rank-1
    /// seeds, and a later call extends a kept state whole or, when it holds
    /// rank-1 seeds the call does not, rolled back to its box.
    #[test]
    fn kept_rank_first_states_hold_one_calls_box_and_rank1_seeds() {
        use crate::reduction::ReductionBackend as _;
        use crate::Integral;
        let gram = vec![vec![Atom::num(7)]];
        let mut family = level_sunrise();
        family.propagators[2] = crate::Propagator::quadratic(&[1, 1], &[-1], Atom::num(19), &gram).unwrap();
        family.name = "envelope_rank_first_growth_sunrise".into();
        let small = [Integral(vec![2, 1, 1, 0, 0]), Integral(vec![1, 1, 2, 0, 0])];
        let large = [Integral(vec![3, 2, 1, 0, 0]), Integral(vec![2, 2, 2, 0, 0])];
        let stages = Arc::new(Mutex::new(Vec::new()));
        let record = Arc::clone(&stages);
        let context = crate::RunContext {
            progress: Some(Arc::new(move |event| {
                if let crate::Progress::Stage { name } = event
                    && name.starts_with("envelope dots")
                {
                    record.lock().unwrap().push(name);
                }
            })),
            ..Default::default()
        };
        let backend = crate::RustRedBackend {
            envelope: Some(EnvelopeOptions {
                dots: 0,
                rank: 0,
                masters: true,
                per_sector: true,
                ..Default::default()
            }),
            ..Default::default()
        };
        let epsilon = Rational::from((1, 10));
        RANK1_ORDER.set(Some(Rank1Order::RankFirst));
        kept::STORED.with_borrow_mut(Vec::clear);
        let (mut offered, mut whole, mut rolled) = (Vec::new(), 0, 0);
        kept::private(|| {
            for (call, targets) in [&small[..], &large, &small, &large, &small].into_iter().enumerate() {
                backend.reduce_at_epsilon(&family, targets, &epsilon, &context).unwrap();
                let stored = kept::STORED.with_borrow_mut(std::mem::take);
                let summaries = std::mem::take(&mut *stages.lock().unwrap());
                // Each kept box's summary, in order, with the rank-first state
                // offered beside it.
                let boxes: Vec<(kept::Stored, Option<kept::Stored>)> = {
                    let mut out: Vec<(kept::Stored, Option<kept::Stored>)> = Vec::new();
                    for s in stored {
                        if s.rank_first {
                            out.last_mut().expect("a box before its rank-first state").1 = Some(s);
                        } else {
                            out.push((s, None));
                        }
                    }
                    out
                };
                assert_eq!(boxes.len(), summaries.len(), "call {call}");
                for ((kept_box, rank_first), summary) in boxes.iter().zip(&summaries) {
                    if summary.contains("; extending a rank-first state kept from an earlier call (") {
                        if summary.contains("rolled back to its box's") {
                            rolled += 1;
                        } else {
                            whole += 1;
                        }
                    }
                    let Some(rank_first) = rank_first else { continue };
                    offered.push(rank_first.seeds);
                    let rank1: usize = summary
                        .split_once("rank-1 check: ")
                        .and_then(|(_, rest)| rest.split_once(" seeds"))
                        .and_then(|(count, _)| count.parse().ok())
                        .unwrap_or_else(|| panic!("call {call}: {summary}"));
                    assert!(rank_first.seeds <= kept_box.seeds + rank1, "call {call}: {rank_first:?} beside {kept_box:?}: {summary}");
                }
            }
        });
        RANK1_ORDER.set(None);
        // The larger call extends the smaller call's state whole; the
        // smaller one rolls the larger one's back to its box. Kept states
        // alternate with the calls and do not grow (they grew by every
        // call's rank-1 and dot seeds).
        assert!(whole > 0 && rolled > 0, "offered {offered:?}, whole {whole}, rolled back {rolled}");
        assert_eq!(offered.len(), 5, "{offered:?}");
        assert_eq!((offered[1], offered[2]), (offered[3], offered[4]), "{offered:?}");
    }

    /// Review E3 M3: a tail pivot whose column already has a rule in the
    /// level loop is not followed: its rule is not emitted again, nor are the
    /// pivots only it leads to, and the cases' rules stay the same. Of a few
    /// searches, the first whose reached cases have tail rules is tested.
    #[test]
    fn a_sector_search_leaves_tail_pivots_the_level_loop_has_rules_for() {
        let epsilon = Rational::from((1, 2700));
        let family = level_sunrise().convert_at_epsilon(Some(&epsilon)).unwrap().family;
        let sources = SourceSystem::<5>::from_family_with_lorentz(&family, false).unwrap();
        let top = [true, true, true, false, false];
        let solver = sector_solver(&sources, top, None, &[]);
        let candidates: [&[[i16; 5]]; 3] = [
            &[[2, 2, 1, 0, 0], [1, 1, 1, -2, 0], [2, 1, 1, -1, -1], [1, 1, 1, 0, 0], [3, 1, 1, 0, 0]],
            &[[2, 1, 1, -1, -1], [1, 1, 1, 0, -1]],
            &[[3, 1, 1, 0, 0], [2, 2, 1, 0, 0]],
        ];
        let mut tested = 0;
        for cases in candidates {
            let ordered = rustred_order(cases);
            for depth in 2..=3 {
                let plain = sector_search(&sources, solver.ordering(), &ordered, depth, &[], false);
                let tails: Vec<[i16; 5]> =
                    plain.batch.rules.iter().map(|r| r.target).filter(|t| !ordered.contains(t)).collect();
                if tails.is_empty() {
                    continue;
                }
                assert_eq!(plain.ruled, 0);
                let own = |found: &SectorSearch<5>| -> Vec<([i16; 5], Vec<([i16; 5], rustred::algebra::Coefficient)>)> {
                    found.batch.rules.iter().filter(|r| ordered.contains(&r.target)).map(|r| (r.target, r.rhs.clone())).collect()
                };
                // Every tail ruled: no tail rule, the same cases' rules.
                let all = sector_search_ruled(&sources, solver.ordering(), &ordered, depth, &[], false, &|p| tails.contains(p));
                assert!(all.batch.rules.iter().all(|r| ordered.contains(&r.target)), "{}", all.summary);
                assert!(all.ruled > 0 && all.ruled <= tails.len(), "{}", all.summary);
                // Fewer rows replayed exactly: the ruled pivots' formations
                // are needed only as far as the cases' own need them.
                assert!(all.summary.contains(&format!(", {} tail pivots left to the level loop's rules", all.ruled)), "{}", all.summary);
                assert!(own(&all) == own(&plain), "{}\n{}", all.summary, plain.summary);
                assert!(all.exact_trace_rows <= plain.exact_trace_rows, "{}\n{}", all.summary, plain.summary);
                assert_eq!(all.batch.residuals, plain.batch.residuals);
                // One tail ruled: it alone is not emitted again.
                let first = tails[0];
                let one = sector_search_ruled(&sources, solver.ordering(), &ordered, depth, &[], false, &|p| *p == first);
                assert_eq!(one.ruled, 1, "{}", one.summary);
                assert!(one.batch.rules.iter().all(|r| r.target != first), "{}", one.summary);
                assert!(own(&one) == own(&plain), "{}", one.summary);
                for rule in &one.batch.rules {
                    assert!(tails.contains(&rule.target) || ordered.contains(&rule.target), "{:?}", rule.target);
                }
                tested += 1;
            }
            if tested > 0 {
                break;
            }
        }
        assert!(tested > 0, "no candidate search has tail rules");
    }

    /// Review E3 L6: an untaken `masters` check with the rank-1 check on a
    /// copy of the box in the solvers' order (`standard`, D5b, and
    /// `fallback`) keeps as masters only leaves before it that a taken copy
    /// leaves too, as `an_untaken_check_keeps_no_leaf_its_rank1_check_reduces`
    /// checks for the rank-first order.
    #[test]
    fn an_untaken_check_with_a_rank1_copy_keeps_no_leaf_the_copy_reduces() {
        let requested: Vec<crate::Integral> = [vec![2, 2, 1, 0, 0], vec![3, 1, 1, 0, 0], vec![1, 0, 1, 0, 0], vec![1, 1, 0, 0, 0], vec![1, 1, 1, 0, 0], vec![1, 1, 2, 0, 0], vec![1, 2, 1, 0, 0], vec![2, 1, 1, 0, 0]]
            .into_iter()
            .map(crate::Integral)
            .collect();
        let fake = crate::Integral(vec![3, 1, 1, 0, 0]);
        for (order, denominator) in [(Rank1Order::Standard, 3307), (Rank1Order::Fallback, 3309)] {
            RANK1_ORDER.set(Some(order));
            let taken = envelope_round_with(&rank1_sunrise(), &requested, 0, &Rational::from((1, denominator)), true, false);
            UNTAKEN.set(Some(Untaken::Check));
            let untaken = envelope_round_with(&rank1_sunrise(), &requested, 0, &Rational::from((1, denominator + 100)), true, false);
            UNTAKEN.set(None);
            RANK1_ORDER.set(None);
            // The copy is taken and reduces `[3, 1, 1, 0, 0]` (the dot
            // check's 8 leaves include it).
            assert!(taken.summary().contains(" on a copy of the box (") && taken.summary().contains("), taken; "), "{order:?}: {}", taken.summary());
            assert!(!taken.of(&fake).contains_key(&fake), "{order:?}: {:?}", taken.of(&fake));
            assert!(untaken.summary().contains("), taken; not taken with the dot check; "), "{order:?}: {}", untaken.summary());
            let line = untaken
                .stages
                .iter()
                .find(|s| s.starts_with("envelope: masters check not taken"))
                .unwrap_or_else(|| panic!("{order:?}: {:?}", untaken.stages));
            assert!(line.ends_with("; the check is undone, and 7 of the 8 leaves before it are kept as masters"), "{order:?}: {line}");
        }
    }
}
