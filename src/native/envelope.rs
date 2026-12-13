//! A bounded closure: one Laporta system over a fixed seed envelope instead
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

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::sync::Arc;
use std::time::Instant;

use rustred::algebra::{Coefficient, CoefficientPolynomial};
use rustred::solver::{Integral as NativeIntegral, IntegralOrder, SourceSystem};
use symbolica::domains::rational_polynomial::FromNumeratorAndDenominator;
use symbolica::prelude::*;

use super::parametric::memo::{RawBatch, RawRule};
use crate::Result;
use crate::reduction::EnvelopeOptions;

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

/// Seeds of one box: every sector, at most `dots` dots on its lines and at
/// most `rank` numerator powers on the other slots.
fn seeds<const N: usize>(sectors: &[[bool; N]], dots: usize, rank: usize) -> Vec<[i16; N]> {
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
    for sector in sectors {
        let on: Vec<usize> = (0..N).filter(|&a| sector[a]).collect();
        let off: Vec<usize> = (0..N).filter(|&a| !sector[a]).collect();
        let (mut d, mut r) = (Vec::new(), Vec::new());
        compositions(on.len(), dots, &mut d);
        compositions(off.len(), rank, &mut r);
        for d in &d {
            for r in &r {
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

fn seed_count<const N: usize>(sectors: &[[bool; N]], dots: usize, rank: usize) -> u128 {
    sectors
        .iter()
        .map(|s| {
            let lines = s.iter().filter(|&&a| a).count();
            binomial(lines + dots, dots) * binomial(N - lines + rank, rank)
        })
        .sum()
}

/// The envelope's outcome.
pub(super) enum Outcome<const N: usize> {
    /// Exact rules for the reached pivots, and the leaves the targets reduce
    /// onto with a nonzero coefficient at the modular point.
    Reduced {
        batch: RawBatch<N>,
        leaves: Vec<[i16; N]>,
        /// The leaves strictly inside the box: no row of theirs leaves it.
        interior: Vec<[i16; N]>,
        summary: String,
    },
    /// The closure must reduce the targets; the reason names the limit.
    Declined(String),
}

/// One modular elimination of a box.
struct Modular<const N: usize> {
    seeds: Vec<[i16; N]>,
    /// Integrals by rank: 0 is the hardest.
    keys: Vec<[i16; N]>,
    ids: HashMap<[i16; N], u32>,
    /// (seed, template) of each row, in elimination order.
    origins: Vec<(u32, u16)>,
    /// Monic pivot rows by lead, entries in increasing rank.
    pivots: Vec<Option<Vec<(u32, u64)>>>,
    /// The elimination-order row index of each pivot.
    row_of_pivot: Vec<u32>,
    /// The pivots each pivot row was reduced by before it became one.
    formation: Vec<Vec<u32>>,
    rows: usize,
    entries: usize,
    pivot_entries: usize,
    /// The pivot pass alone, and its row operations in parallel and in order.
    pivoting: std::time::Duration,
    operations: [usize; 2],
}

/// Boxes with at least this many rows are eliminated in parallel windows.
const PARALLEL_ROWS: usize = 50_000;
const PARALLEL_WINDOW: usize = 8_192;
const PARALLEL_PASS: usize = 32;
const PARALLEL_CHUNK: usize = 256;

/// Run `f(0..n)`, in parallel where the caller has workers.
pub(super) type Parallel<'a> = &'a dyn Fn(usize, &(dyn Fn(usize) + Sync));

/// Reduce `row` by the monic `pivots` at its leading integral until it has
/// none there; `used` records the leads. Returns whether a row is left.
fn reduce_row(
    pivots: &[Option<Vec<(u32, u64)>>],
    row: &mut Vec<(u32, u64)>,
    used: &mut Vec<u32>,
    scratch: &mut Vec<(u32, u64)>,
) -> bool {
    loop {
        let Some(&(lead, coefficient)) = row.first() else { return false };
        let Some(pivot) = &pivots[lead as usize] else { return true };
        // row -= coefficient * pivot (the pivot is monic).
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

/// The pivots of a semi-echelon elimination of `rows` (each sorted by
/// increasing rank, the rows easiest lead first).
struct Echelon {
    pivots: Vec<Option<Vec<(u32, u64)>>>,
    row_of_pivot: Vec<u32>,
    formation: Vec<Vec<u32>>,
    pivot_entries: usize,
    /// Pivot subtractions in parallel rounds and in order.
    operations: [usize; 2],
}

/// Eliminate `rows` one after the other: each is reduced at its leading
/// integral until no pivot is there and then becomes that pivot (monic).
/// With `window < rows.len()`, in parallel windows with the same result.
fn echelon(
    rows: Vec<Vec<(u32, u64)>>,
    unknowns: usize,
    window: usize,
    check: &dyn Fn() -> Result<()>,
    parallel: Parallel<'_>,
) -> Result<Echelon> {
    let row_count = rows.len();
    let mut pivots: Vec<Option<Vec<(u32, u64)>>> = vec![None; unknowns];
    let mut row_of_pivot = vec![u32::MAX; unknowns];
    let mut formation: Vec<Vec<u32>> = vec![Vec::new(); unknowns];
    let mut pivot_entries = 0usize;
    // Row operations (pivot subtractions) in parallel and in order.
    let mut operations = [0usize; 2];
    // Rows come easiest lead first, and reducing a row only moves its lead to
    // easier integrals. So no pivot exists at a row's initial lead before the
    // first row with that lead, which becomes its pivot unchanged; and only
    // rows after it in this order can reach it. A window's first rows of each
    // lead are therefore pivots in advance, and every other row of the window
    // is reduced in parallel against them and the earlier pivots. In order,
    // each then continues against the pivots that earlier rows of the window
    // formed, exactly as one row after the other would: the pivots, their
    // rows and their formation are those of the sequential elimination. A
    // row is only ever reduced by pivots that exist when its turn comes.
    let leads: Vec<u32> = rows.iter().map(|row| row[0].0).collect();
    let mut rows = rows.into_iter().map(|row| (row, Vec::new())).collect::<Vec<_>>();
    let mut start = 0usize;
    while start < row_count {
        check()?;
        let end = (start + window).min(row_count);
        let mut first = vec![false; end - start];
        for index in start..end {
            let lead = leads[index];
            if (index == 0 || leads[index - 1] != lead) && pivots[lead as usize].is_none() {
                first[index - start] = true;
                let (mut row, _) = std::mem::take(&mut rows[index]);
                let scale = inv(row[0].1);
                for entry in row.iter_mut() {
                    entry.1 = mul(entry.1, scale);
                }
                pivot_entries += row.len();
                row_of_pivot[lead as usize] = index as u32;
                pivots[lead as usize] = Some(row);
            }
        }
        // Rounds: the window's remaining rows are reduced in parallel as far
        // as the pivots so far allow, then finalized in order; once a pass
        // has finalized `PARALLEL_PASS` rows it stops at the next row that a
        // pivot formed in this window still reduces, and the rest go back to
        // a parallel round.
        let pending = (start..end).filter(|&i| !first[i - start]).collect::<Vec<_>>();
        let mut next = 0usize;
        let mut scratch = Vec::new();
        while next < pending.len() {
            if window < row_count {
                let blocked = pending[next..]
                    .iter()
                    .copied()
                    .filter(|&i| rows[i].0.first().is_some_and(|&(lead, _)| pivots[lead as usize].is_some()))
                    .collect::<Vec<_>>();
                let slots = blocked
                    .iter()
                    .map(|&i| std::sync::Mutex::new(std::mem::take(&mut rows[i])))
                    .collect::<Vec<_>>();
                let frozen = &pivots;
                // At least 64 items where there are rows for them.
                let size = slots.len().div_ceil(64).clamp(1, PARALLEL_CHUNK);
                parallel(slots.len().div_ceil(size), &|item| {
                    let mut scratch = Vec::new();
                    for slot in &slots[item * size..((item + 1) * size).min(slots.len())] {
                        let mut slot = slot.lock().unwrap_or_else(|poisoned| poisoned.into_inner());
                        let (row, used) = &mut *slot;
                        reduce_row(frozen, row, used, &mut scratch);
                    }
                });
                for (&i, slot) in blocked.iter().zip(slots) {
                    let before = rows[i].1.len();
                    rows[i] = slot.into_inner().unwrap_or_else(|poisoned| poisoned.into_inner());
                    operations[0] += rows[i].1.len() - before;
                }
            }
            let mut finalized = 0usize;
            while next < pending.len() {
                let index = pending[next];
                let blocked = rows[index].0.first().is_some_and(|&(lead, _)| pivots[lead as usize].is_some());
                if blocked && window < row_count && finalized >= PARALLEL_PASS {
                    break;
                }
                let (mut row, mut used) = std::mem::take(&mut rows[index]);
                let before = used.len();
                let left = reduce_row(&pivots, &mut row, &mut used, &mut scratch);
                operations[1] += used.len() - before;
                if left {
                    let lead = row[0].0;
                    let scale = inv(row[0].1);
                    for entry in row.iter_mut() {
                        entry.1 = mul(entry.1, scale);
                    }
                    pivot_entries += row.len();
                    formation[lead as usize] = used;
                    row_of_pivot[lead as usize] = index as u32;
                    pivots[lead as usize] = Some(row);
                }
                next += 1;
                finalized += 1;
            }
        }
        start = end;
    }
    Ok(Echelon {
        pivots,
        row_of_pivot,
        formation,
        pivot_entries,
        operations,
    })
}

#[allow(clippy::too_many_arguments)]
fn eliminate<const N: usize>(
    templates: &[Vec<Template<N>>],
    indices: &[usize; N],
    parameters: &[u64],
    sectors: &HashSet<[bool; N]>,
    zero: &HashSet<[bool; N]>,
    orders: &HashMap<[bool; N], IntegralOrder<N>>,
    seeds: Vec<[i16; N]>,
    check: &dyn Fn() -> Result<()>,
    parallel: Parallel<'_>,
) -> Result<std::result::Result<Modular<N>, String>> {
    let mut ids: HashMap<[i16; N], u32> = HashMap::new();
    let mut keys: Vec<[i16; N]> = Vec::new();
    let mut rows: Vec<Vec<(u32, u64)>> = Vec::new();
    let mut origins: Vec<(u32, u16)> = Vec::new();
    let mut entries = 0usize;
    let mut values = parameters.to_vec();
    let mut row: HashMap<u32, u64> = HashMap::new();
    for (seed_index, seed) in seeds.iter().enumerate() {
        if seed_index % 4096 == 0 {
            check()?;
        }
        for (axis, &variable) in indices.iter().enumerate() {
            values[variable] = signed(i64::from(seed[axis]));
        }
        for (template_index, template) in templates.iter().enumerate() {
            row.clear();
            for term in template {
                let mut powers = [0i16; N];
                for axis in 0..N {
                    powers[axis] = term.fixed[axis].unwrap_or(seed[axis] + term.offsets[axis]);
                }
                let sector = powers.map(|n| n > 0);
                if zero.contains(&sector) {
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
                if value == 0 {
                    continue;
                }
                if !sectors.contains(&sector) {
                    return Ok(Err(format!(
                        "a row of seed {seed:?} reaches {powers:?}, outside the targets' nonzero subsectors"
                    )));
                }
                let id = *ids.entry(powers).or_insert_with(|| {
                    keys.push(powers);
                    (keys.len() - 1) as u32
                });
                let slot = row.entry(id).or_insert(0);
                *slot = add(*slot, value);
            }
            let kept: Vec<(u32, u64)> = row.iter().filter(|(_, v)| **v != 0).map(|(k, v)| (*k, *v)).collect();
            if !kept.is_empty() {
                entries += kept.len();
                rows.push(kept);
                origins.push((seed_index as u32, template_index as u16));
            }
        }
    }
    check()?;
    // Renumber by the solvers' order: 0 is the hardest integral. Integrals in
    // different sectors compare by sector-independent aggregates, so each
    // integral's own sector order gives one consistent total order.
    let integrals = keys
        .iter()
        .map(|p| NativeIntegral::numeric(*p))
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(super::native_error)?;
    let mut sorted: Vec<u32> = (0..keys.len() as u32).collect();
    sorted.sort_by(|&a, &b| {
        let sector = keys[a as usize].map(|n| n > 0);
        orders[&sector].compare(&integrals[a as usize], &integrals[b as usize])
    });
    drop(integrals);
    let mut rank_of = vec![0u32; keys.len()];
    for (rank, &id) in sorted.iter().enumerate() {
        rank_of[id as usize] = rank as u32;
    }
    for row in &mut rows {
        for entry in row.iter_mut() {
            entry.0 = rank_of[entry.0 as usize];
        }
        row.sort_unstable_by_key(|e| e.0);
    }
    let keys: Vec<[i16; N]> = sorted.iter().map(|&id| keys[id as usize]).collect();
    let ids: HashMap<[i16; N], u32> = keys.iter().enumerate().map(|(r, p)| (*p, r as u32)).collect();
    // Easiest leading integral first, shorter rows first among equal leads.
    let mut permutation: Vec<usize> = (0..rows.len()).collect();
    permutation.sort_by(|&a, &b| rows[b][0].0.cmp(&rows[a][0].0).then(rows[a].len().cmp(&rows[b].len())));
    let origins: Vec<(u32, u16)> = permutation.iter().map(|&i| origins[i]).collect();
    let mut taken: Vec<Option<Vec<(u32, u64)>>> = rows.into_iter().map(Some).collect();
    let rows: Vec<Vec<(u32, u64)>> = permutation.iter().map(|&i| taken[i].take().expect("row")).collect();
    drop(taken);
    let unknowns = keys.len();
    let row_count = rows.len();
    let window = if row_count >= PARALLEL_ROWS { PARALLEL_WINDOW } else { row_count.max(1) };
    let pivoting = Instant::now();
    let Echelon {
        pivots,
        row_of_pivot,
        formation,
        pivot_entries,
        operations,
    } = echelon(rows, unknowns, window, check, parallel)?;
    let pivoting = pivoting.elapsed();
    Ok(Ok(Modular {
        seeds,
        keys,
        ids,
        origins,
        pivots,
        row_of_pivot,
        formation,
        rows: row_count,
        entries,
        pivot_entries,
        pivoting,
        operations,
    }))
}

/// The exact pivot rows of `needed` (elimination row index, modular lead),
/// eliminated in their modular order over rational functions of the
/// parameters; `Err` names the first disagreement with the modular rows.
#[allow(clippy::too_many_arguments)]
fn exact_pivots<const N: usize>(
    sources: &SourceSystem<N>,
    modular: &Modular<N>,
    needed: &[(u32, u32)],
    zero: &HashSet<[bool; N]>,
    parameters: &[u64],
    check: &dyn Fn() -> Result<()>,
) -> Result<std::result::Result<HashMap<u32, Vec<(u32, Coefficient)>>, String>> {
    let variables = sources.coefficient_variables();
    let indices = *sources.index_variables();
    let positions: Vec<usize> = (0..variables.len()).filter(|v| !indices.contains(v)).collect();
    let parameter_variables = Arc::new(positions.iter().map(|&v| variables[v].clone()).collect::<Vec<_>>());
    let zero_poly = CoefficientPolynomial::new(&Z, None, parameter_variables);
    let one = zero_poly.one();
    let point: Vec<u64> = positions.iter().map(|&v| parameters[v]).collect();
    let evaluate = |poly: &CoefficientPolynomial| {
        let mut total = 0u64;
        for monomial in poly {
            let mut product = integer_mod(monomial.coefficient);
            for (variable, &e) in monomial.exponents.iter().enumerate() {
                if e > 0 {
                    product = mul(product, pow(point[variable], u64::from(e)));
                }
            }
            total = add(total, product);
        }
        total
    };
    let value_of = |c: &Coefficient| -> Option<u64> {
        let denominator = evaluate(&c.denominator);
        (denominator != 0).then(|| mul(evaluate(&c.numerator), inv(denominator)))
    };
    let mut pivots: HashMap<u32, Vec<(u32, Coefficient)>> = HashMap::with_capacity(needed.len());
    for (count, &(row_index, lead)) in needed.iter().enumerate() {
        if count % 1024 == 0 {
            check()?;
        }
        let (seed_index, template_index) = modular.origins[row_index as usize];
        let seed = modular.seeds[seed_index as usize];
        let mut row: BTreeMap<u32, CoefficientPolynomial> = BTreeMap::new();
        for term in &sources.rows()[template_index as usize] {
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
            let mut poly = zero_poly.clone();
            for monomial in &term.coefficient {
                let mut c = monomial.coefficient.clone();
                let mut exponents = vec![0u16; positions.len()];
                for (variable, &e) in monomial.exponents.iter().enumerate() {
                    if e == 0 {
                        continue;
                    }
                    if let Some(axis) = indices.iter().position(|&i| i == variable) {
                        let base = Integer::from(i64::from(seed[axis]));
                        for _ in 0..e {
                            c = &c * &base;
                        }
                    } else {
                        let k = positions.iter().position(|&p| p == variable).expect("parameter");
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
            let Some(&id) = modular.ids.get(&powers) else {
                return Ok(Err(format!(
                    "exact row term {powers:?} has no modular image (a coefficient vanishes at the modular point)"
                )));
            };
            let slot = row.entry(id).or_insert_with(|| zero_poly.clone());
            *slot = &*slot + &poly;
        }
        let mut row: Vec<(u32, Coefficient)> = row
            .into_iter()
            .filter(|(_, p)| !p.is_zero())
            .map(|(id, p)| {
                (
                    id,
                    <Coefficient as FromNumeratorAndDenominator<IntegerRing, IntegerRing, u16>>::from_num_den(
                        p,
                        one.clone(),
                        &Z,
                        false,
                    ),
                )
            })
            .collect();
        loop {
            let Some(&(head, _)) = row.first() else {
                return Ok(Err(format!(
                    "the exact row for modular lead {:?} vanishes",
                    modular.keys[lead as usize]
                )));
            };
            match pivots.get(&head) {
                None => {
                    if head != lead {
                        return Ok(Err(format!(
                            "the exact row for modular lead {:?} leads with {:?}",
                            modular.keys[lead as usize], modular.keys[head as usize]
                        )));
                    }
                    let scale = row[0].1.clone();
                    for entry in row.iter_mut() {
                        entry.1 = &entry.1 / &scale;
                    }
                    let image = modular.pivots[lead as usize].as_ref().expect("modular pivot");
                    let same = image.len() == row.len()
                        && image
                            .iter()
                            .zip(&row)
                            .all(|(a, b)| a.0 == b.0 && value_of(&b.1) == Some(a.1));
                    if !same {
                        return Ok(Err(format!(
                            "the exact pivot of {:?} differs from its modular image",
                            modular.keys[lead as usize]
                        )));
                    }
                    pivots.insert(head, row);
                    break;
                }
                Some(pivot) => {
                    let factor = row[0].1.clone();
                    let mut merged: Vec<(u32, Coefficient)> = Vec::with_capacity(row.len() + pivot.len());
                    let (mut i, mut j) = (1, 1);
                    while i < row.len() || j < pivot.len() {
                        if j >= pivot.len() || (i < row.len() && row[i].0 < pivot[j].0) {
                            merged.push(row[i].clone());
                            i += 1;
                        } else if i >= row.len() || pivot[j].0 < row[i].0 {
                            merged.push((pivot[j].0, -(&factor * &pivot[j].1)));
                            j += 1;
                        } else {
                            let v = &row[i].1 - &(&factor * &pivot[j].1);
                            if !v.is_zero() {
                                merged.push((row[i].0, v));
                            }
                            i += 1;
                            j += 1;
                        }
                    }
                    row = merged;
                }
            }
        }
    }
    Ok(Ok(pivots))
}

/// Reduce `targets` (concrete, in nonzero sectors) over the seed envelope of
/// `options`. `orders` holds the order of every sector in `sectors`.
#[allow(clippy::too_many_arguments)]
pub(super) fn reduce<const N: usize>(
    sources: &SourceSystem<N>,
    targets: &[[i16; N]],
    sectors: &[[bool; N]],
    orders: &HashMap<[bool; N], IntegralOrder<N>>,
    zero: &[[bool; N]],
    options: &EnvelopeOptions,
    check: &dyn Fn() -> Result<()>,
    parallel: Parallel<'_>,
    emit: &mut dyn FnMut(String) -> Result<()>,
) -> Result<Outcome<N>> {
    if targets.is_empty() {
        return Ok(Outcome::Declined("no targets in nonzero sectors".into()));
    }
    let variables = sources.coefficient_variables();
    let indices = *sources.index_variables();
    // A fixed pseudo-random point of every parameter; the index variables
    // take each seed's values.
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let parameters: Vec<u64> = (0..variables.len())
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % P
        })
        .collect();
    let templates = templates(sources);
    let tops: HashSet<[bool; N]> = targets.iter().map(|t| t.map(|n| n > 0)).collect();
    let (max_dots, max_rank) = targets.iter().fold((0, 0), |(d, r), t| {
        let (_, dots, rank) = weight(t);
        (d.max(dots), r.max(rank))
    });
    let sector_set: HashSet<[bool; N]> = sectors.iter().copied().collect();
    let zero_set: HashSet<[bool; N]> = zero.iter().copied().collect();
    let (mut extra_dots, mut extra_rank) = (usize::from(options.dots), usize::from(options.rank));
    let mut widenings = 0u8;
    // With `masters`: the leaves of the last box before its one-dot check.
    let mut checked: Option<HashSet<[i16; N]>> = None;
    loop {
        let started = Instant::now();
        let (seed_dots, seed_rank) = (max_dots + extra_dots, max_rank + extra_rank);
        let equations = seed_count(sectors, seed_dots, seed_rank) * templates.len() as u128;
        if equations > options.max_equations as u128 {
            return Ok(Outcome::Declined(format!(
                "the seed box with dots <= {seed_dots} and rank <= {seed_rank} over {} sectors has {equations} equations, above max_equations = {}",
                sectors.len(),
                options.max_equations
            )));
        }
        let seeds = seeds(sectors, seed_dots, seed_rank);
        // A large box can take minutes on one core; say what is being solved.
        if equations >= 100_000 {
            emit(format!(
                "envelope: eliminating {} targets over dots <= {seed_dots}, rank <= {seed_rank}: {} seeds over {} sectors, {equations} equations",
                targets.len(),
                seeds.len(),
                sectors.len()
            ))?;
        }
        let modular = match eliminate(
            &templates,
            &indices,
            &parameters,
            &sector_set,
            &zero_set,
            orders,
            seeds,
            check,
            parallel,
        )? {
            Ok(modular) => modular,
            Err(reason) => return Ok(Outcome::Declined(reason)),
        };
        let eliminated = started.elapsed();
        let unknowns = modular.keys.len();
        // The targets' expansions at the modular point, by one sweep each in
        // increasing rank: every pivot tail holds only easier integrals.
        let mut leaves: BTreeMap<u32, usize> = BTreeMap::new();
        let mut accumulator = vec![0u64; unknowns];
        for target in targets {
            let Some(&first) = modular.ids.get(target) else {
                // A target in no row is its own leaf.
                continue;
            };
            accumulator[first as usize] = 1;
            for current in first as usize..unknowns {
                let value = accumulator[current];
                if value == 0 {
                    continue;
                }
                accumulator[current] = 0;
                match &modular.pivots[current] {
                    Some(pivot) => {
                        for &(child, c) in &pivot[1..] {
                            let slot = &mut accumulator[child as usize];
                            *slot = sub(*slot, mul(value, c));
                        }
                    }
                    None => *leaves.entry(current as u32).or_default() += 1,
                }
            }
        }
        let mut leaf_powers: Vec<[i16; N]> = leaves.keys().map(|&l| modular.keys[l as usize]).collect();
        for target in targets {
            if !modular.ids.contains_key(target) {
                leaf_powers.push(*target);
            }
        }
        // Leaves that are no seed (a row reached them from inside the box),
        // in any sector, and leaves of a target's own sector on a nonzero
        // face of the box, whose own rows reach outside it.
        let (dots_face, rank_face) = (seed_dots > 0, seed_rank > 0);
        let outside: Vec<[i16; N]> = leaf_powers
            .iter()
            .filter(|p| {
                let (_, dots, rank) = weight(*p);
                dots > seed_dots || rank > seed_rank
            })
            .copied()
            .collect();
        let boundary: Vec<[i16; N]> = leaf_powers
            .iter()
            .filter(|p| tops.contains(&p.map(|n| n > 0)))
            .filter(|p| {
                let (_, dots, rank) = weight(*p);
                (dots_face && dots == seed_dots) || (rank_face && rank == seed_rank)
            })
            .copied()
            .collect();
        if checked.is_none()
            && !(outside.is_empty() && boundary.is_empty())
            && widenings < options.widenings
        {
            let more_dots = outside.iter().any(|p| weight(p).1 > seed_dots)
                || (dots_face && boundary.iter().any(|p| weight(p).1 == seed_dots));
            let more_rank = outside.iter().any(|p| weight(p).2 > seed_rank)
                || (rank_face && boundary.iter().any(|p| weight(p).2 == seed_rank));
            let (next_dots, next_rank) = (
                extra_dots + usize::from(more_dots),
                extra_rank + usize::from(more_rank),
            );
            let next = seed_count(sectors, max_dots + next_dots, max_rank + next_rank) * templates.len() as u128;
            let example = outside.first().or(boundary.first()).expect("a leaf");
            if next <= options.max_equations as u128 {
                emit(format!(
                    "envelope widened from dots <= {seed_dots}, rank <= {seed_rank}: {} leaves lie outside the box and {} on its face in the targets' sectors, e.g. {example:?}; the next box has {next} equations",
                    outside.len(),
                    boundary.len(),
                ))?;
                widenings += 1;
                (extra_dots, extra_rank) = (next_dots, next_rank);
                continue;
            }
            emit(format!(
                "envelope not widened from dots <= {seed_dots}, rank <= {seed_rank}: the next box has {next} equations, above max_equations = {}; {} leaves outside the box and {} on its face go to the level loop",
                options.max_equations,
                outside.len(),
                boundary.len(),
            ))?;
        }
        // A leaf is kept as a master only if one more dot does not reduce it
        // either: derivatives add dots, and a leaf a larger box reduces would
        // otherwise bring its derivatives into the basis too.
        if options.masters && checked.is_none() {
            let next = seed_count(sectors, seed_dots + 1, seed_rank) * templates.len() as u128;
            checked = Some(HashSet::new());
            if next <= options.max_equations as u128 {
                emit(format!(
                    "envelope: checking its {} leaves against dots <= {}, rank <= {seed_rank} ({next} equations) before keeping any as masters",
                    leaf_powers.len(),
                    seed_dots + 1
                ))?;
                checked = Some(leaf_powers.iter().copied().collect());
                extra_dots += 1;
                continue;
            }
            emit(format!(
                "envelope keeps no masters: its check box (dots <= {}, rank <= {seed_rank}) has {next} equations, above max_equations = {}",
                seed_dots + 1,
                options.max_equations
            ))?;
        }
        // Structural reach: every pivot in the targets' pivot tails, whatever
        // the values; then every pivot their formation used.
        let mut structural = vec![false; unknowns];
        let mut stack: Vec<u32> = targets.iter().filter_map(|t| modular.ids.get(t).copied()).collect();
        while let Some(node) = stack.pop() {
            if std::mem::replace(&mut structural[node as usize], true) {
                continue;
            }
            if let Some(pivot) = &modular.pivots[node as usize] {
                stack.extend(pivot[1..].iter().map(|e| e.0).filter(|&c| !structural[c as usize]));
            }
        }
        let mut needed = vec![false; unknowns];
        let mut stack: Vec<u32> = (0..unknowns as u32)
            .filter(|&i| structural[i as usize] && modular.pivots[i as usize].is_some())
            .collect();
        while let Some(node) = stack.pop() {
            if std::mem::replace(&mut needed[node as usize], true) {
                continue;
            }
            stack.extend(modular.formation[node as usize].iter().copied().filter(|&c| !needed[c as usize]));
        }
        let mut needed_rows: Vec<(u32, u32)> = (0..unknowns)
            .filter(|&i| needed[i])
            .map(|i| (modular.row_of_pivot[i], i as u32))
            .collect();
        needed_rows.sort_unstable();
        let exact = match exact_pivots(sources, &modular, &needed_rows, &zero_set, &parameters, check)? {
            Ok(exact) => exact,
            Err(reason) => return Ok(Outcome::Declined(reason)),
        };
        let replayed = started.elapsed();
        let mut rules = Vec::new();
        let mut rule_entries = 0usize;
        for (lead, row) in &exact {
            if !structural[*lead as usize] {
                continue;
            }
            rule_entries += row.len() - 1;
            rules.push(RawRule {
                target: modular.keys[*lead as usize],
                rhs: row[1..]
                    .iter()
                    .map(|(id, c)| (modular.keys[*id as usize], -c.clone()))
                    .collect(),
            });
        }
        rules.sort_unstable_by_key(|r| r.target);
        // Inside this box, and with `masters` a leaf of the box before its
        // check as well.
        let interior: Vec<[i16; N]> = leaf_powers
            .iter()
            .filter(|p| {
                let (_, dots, rank) = weight(*p);
                dots <= seed_dots
                    && rank <= seed_rank
                    && !(dots_face && dots == seed_dots)
                    && !(rank_face && rank == seed_rank)
                    && checked.as_ref().is_none_or(|leaves| leaves.contains(*p))
            })
            .copied()
            .collect();
        let mut summary = String::new();
        let _ = write!(
            summary,
            "envelope dots <= {seed_dots}, rank <= {seed_rank}: {} targets, {} seeds over {} sectors, {} equations ({} entries), {} unknowns, {} pivots; {} rules ({} terms) from {} exact rows; {} leaves with a nonzero coefficient, {} outside the box, {} on its face in the targets' sectors; elimination {:.1} s (pivots {:.1} s, {} row operations, {}% in parallel), exact rows {:.1} s",
            targets.len(),
            modular.seeds.len(),
            sectors.len(),
            modular.rows,
            modular.entries,
            unknowns,
            modular.pivots.iter().filter(|p| p.is_some()).count(),
            rules.len(),
            rule_entries,
            needed_rows.len(),
            leaf_powers.len(),
            outside.len(),
            boundary.len(),
            eliminated.as_secs_f64(),
            modular.pivoting.as_secs_f64(),
            modular.operations[0] + modular.operations[1],
            (100 * modular.operations[0]).checked_div(modular.operations[0] + modular.operations[1]).unwrap_or(0),
            (replayed - eliminated).as_secs_f64(),
        );
        let _ = modular.pivot_entries;
        return Ok(Outcome::Reduced {
            batch: RawBatch {
                rules,
                residuals: Vec::new(),
            },
            leaves: leaf_powers,
            interior,
            summary,
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
            assert_eq!(
                seeds(&sectors, dots, rank).len() as u128,
                seed_count(&sectors, dots, rank)
            );
        }
    }

    #[test]
    fn parallel_windows_eliminate_like_one_row_after_the_other() {
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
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
        for (unknowns, count) in [(40usize, 300usize), (120, 900), (25, 1000)] {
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
            rows.sort_by(|a, b| b[0].0.cmp(&a[0].0).then(a.len().cmp(&b.len())));
            // One row after the other, as before the windows.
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
            for window in [1, 3, 7, 64, count] {
                let windowed = echelon(rows.clone(), unknowns, window, &|| Ok(()), &threads).unwrap();
                assert_eq!(windowed.pivots, pivots, "window {window}");
                assert_eq!(windowed.row_of_pivot, row_of_pivot, "window {window}");
                assert_eq!(windowed.formation, formation, "window {window}");
            }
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
        let mut seed = 0xdead_beef_cafe_f00du64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let check = |mut rows: Vec<Vec<(u32, u64)>>, unknowns: usize, windows: &[usize]| {
            rows.sort_by(|a, b| b[0].0.cmp(&a[0].0).then(a.len().cmp(&b.len())));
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
            for &w in windows {
                let w = w.min(rows.len()).max(1);
                let e = echelon(rows.clone(), unknowns, w, &|| Ok(()), &threads).unwrap();
                assert_eq!(e.pivots, pivots, "window {w}");
                assert_eq!(e.row_of_pivot, row_of_pivot, "window {w}");
                assert_eq!(e.formation, formation, "window {w}");
            }
        };
        // 1. All rows multiples of one lead (heavy duplicate leads + exact cancellations).
        let multiples: Vec<Vec<(u32, u64)>> = (0..1000u64)
            .map(|i| vec![(0, 1 + i % 7), (1, 2 * (1 + i % 7)), (2, 3 * (1 + i % 7))])
            .collect();
        check(multiples, 3, &[1, 31, 32, 33, 257, 1000]);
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
        check(combined, unknowns, &[1, 31, 32, 33, 64, 257, 8192]);
    }
}
