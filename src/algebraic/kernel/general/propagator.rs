//! Signed propagators of a whole connection for the error bounds.
//!
//! The componentwise bounds of [`growth`](super::growth) take moduli at every
//! coupling between blocks and epsilon orders and at the end of every chart, and
//! lose the cancellations between them. Near a singular surface those can be large:
//! at a collinear corner of a two-loop system the bound of an inherited error
//! exceeded the actual one by seven orders of magnitude.
//!
//! The propagator `U` of the connection over one chart is itself the solution of
//! the differential equation, and it is sparse: a row couples only to the columns
//! that it depends on, directly or indirectly, and the epsilon orders only through
//! their difference. It needs no accuracy beyond what the cancellations cost, so
//! some Taylor orders in binary64 arithmetic suffice. The errors that entered in one
//! chart are carried to the end of the path by the product of the later
//! propagators, with their signs; moduli are taken once, of that product.
//!
//! The error of a computed propagator is bounded, not estimated: its Taylor
//! polynomial `U_c` obeys `U_c' = A U_c + d` with a defect `d` that consists of the
//! products of the coefficients that the truncated recurrence leaves out, of the
//! rounding of the recurrence, and of the uncertainty of the series of `A`. All three
//! are bounded by sums of moduli over the step, and the error
//! `U_c(h) - U(h, 0) = int_0^h U(h, s) d(s) ds` by the componentwise propagation of
//! that defect. A propagator that leaves the binary64 range is not used: the
//! componentwise bounds at the end of that chart start anew.
use super::growth::{CouplingBound, StepGrowth};
use super::*;

/// Accuracy for which the Taylor order of a propagator is chosen at first.
const PROPAGATOR_DIGITS: f64 = 5.0;
/// Smallest Taylor order of a propagator, and how far it may exceed the order
/// of the chart.
const ORDERS: (usize, usize) = (5, 64);
/// A truncation error below this fraction of the bound itself needs no higher
/// Taylor order.
const TRUNCATION_SHARE: f64 = 0.05;
/// Charts whose propagators are kept; their product is then folded into one
/// bound.
const WINDOW: usize = 32;
/// Multiply-adds of one propagator beyond which none is computed.
const MAX_WORK: f64 = 4e9;
/// Allowance for the products of one number that underflow: far above the sum
/// of the losses of all of them.
const UNDERFLOW: f64 = f64::MIN_POSITIVE * 4096.0;

/// The columns that every row depends on, and the maps between those lists.
#[derive(Debug)]
pub(super) struct Closure {
    /// Columns of every row, ascending; the row itself is one of them.
    columns: Vec<Vec<u32>>,
    /// Index of the first pair (row, column) of every row.
    starts: Vec<usize>,
    /// For every pair (row, column) the start of its list in `maps`.
    map_starts: Vec<usize>,
    /// For every pair `(i, j)` and every column `c` of `j`: the place of `c`
    /// among the columns of `i`.
    maps: Vec<u32>,
    /// For every pair the lowest epsilon order at which the column reaches the
    /// row.
    first: Vec<usize>,
    /// The pair of every position of the connection; `usize::MAX` for those of
    /// higher epsilon orders.
    position_pairs: Vec<usize>,
    /// Largest number of columns of a row.
    longest: usize,
    /// Multiply-adds of one Taylor product of every epsilon order.
    work: f64,
}

impl Closure {
    /// The dependencies through the first `orders` epsilon orders of a connection.
    pub(super) fn of_connection(connection: &ExactConnection, orders: usize) -> Option<Self> {
        let mut depends = vec![Vec::new(); connection.dimension];
        for position in &connection.positions {
            if position.order < orders {
                depends[position.row].push((position.column, position.order));
            }
        }
        let mut closure = Self::new(&depends, orders)?;
        // The positions are ordered by row, as the dependencies are.
        let mut pairs = std::mem::take(&mut closure.position_pairs).into_iter();
        closure.position_pairs = connection
            .positions
            .iter()
            .map(|position| {
                if position.order < orders {
                    pairs.next().expect("one pair for every position")
                } else {
                    usize::MAX
                }
            })
            .collect();
        Some(closure)
    }

    /// `depends[i]` lists the columns coupled to row `i` with the epsilon order
    /// of the coupling, for `orders` epsilon orders in all. `None` when the
    /// products of the propagators would be too large.
    fn new(depends: &[Vec<(usize, usize)>], orders: usize) -> Option<Self> {
        let n = depends.len();
        let columns_of = depends
            .iter()
            .map(|row| row.iter().map(|&(column, _)| column).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let blocks = Blocks::new(&columns_of);
        // The members of a strongly connected block share their columns.
        let mut block_columns: Vec<std::collections::BTreeSet<u32>> =
            Vec::with_capacity(blocks.blocks.len());
        for (index, block) in blocks.blocks.iter().enumerate() {
            let mut columns = block
                .iter()
                .map(|&row| row as u32)
                .collect::<std::collections::BTreeSet<_>>();
            for &row in block {
                for &column in &columns_of[row] {
                    let other = blocks.block_of[column];
                    if other != index {
                        columns.extend(block_columns[other].iter().copied());
                    }
                }
            }
            block_columns.push(columns);
        }
        let columns = (0..n)
            .map(|row| {
                block_columns[blocks.block_of[row]]
                    .iter()
                    .copied()
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let size = columns
            .iter()
            .flatten()
            .map(|&column| columns[column as usize].len())
            .sum::<usize>();
        // The products of two propagators.
        if size as f64 * 42.0 > MAX_WORK / 8.0 || size > 1 << 26 {
            return None;
        }
        let mut starts = Vec::with_capacity(n);
        let mut map_starts = Vec::new();
        let mut maps = Vec::with_capacity(size);
        let mut pairs = 0;
        for own in &columns {
            starts.push(pairs);
            pairs += own.len();
            for &column in own {
                map_starts.push(maps.len());
                for target in &columns[column as usize] {
                    maps.push(own.binary_search(target).expect("closure") as u32);
                }
            }
        }
        map_starts.push(maps.len());
        let mut closure = Self {
            longest: columns.iter().map(Vec::len).max().unwrap_or(0),
            columns,
            starts,
            map_starts,
            maps,
            first: vec![usize::MAX; pairs],
            position_pairs: Vec::new(),
            work: 0.0,
        };
        closure.position_pairs = depends
            .iter()
            .enumerate()
            .flat_map(|(row, columns)| columns.iter().map(move |&(column, _)| (row, column)))
            .map(|(row, column)| closure.pair(row, column))
            .collect();
        // The lowest epsilon orders, block by block; inside a block until
        // nothing changes.
        for row in 0..n {
            let pair = closure.pair(row, row);
            closure.first[pair] = 0;
        }
        for block in &blocks.blocks {
            loop {
                let mut changed = false;
                for &row in block {
                    for &(column, order) in &depends[row] {
                        let pair = closure.pair(row, column);
                        let source = closure.starts[column];
                        for place in 0..closure.columns[column].len() {
                            let reached = closure.first[source + place].saturating_add(order);
                            let target = closure.starts[row]
                                + closure.maps[closure.map_starts[pair] + place] as usize;
                            if reached < closure.first[target] {
                                closure.first[target] = reached;
                                changed = true;
                            }
                        }
                    }
                }
                if !changed {
                    break;
                }
            }
        }
        closure.work = depends
            .iter()
            .flatten()
            .map(|&(column, order)| {
                let start = closure.starts[column];
                closure.first[start..start + closure.columns[column].len()]
                    .iter()
                    .map(|&first| 2 * orders.saturating_sub(first.saturating_add(order)))
                    .sum::<usize>() as f64
            })
            .sum();
        Some(closure)
    }

    fn pairs(&self) -> usize {
        self.map_starts.len() - 1
    }

    /// The place of `column` among the columns of `row`.
    fn pair(&self, row: usize, column: usize) -> usize {
        self.starts[row]
            + self.columns[row]
                .binary_search(&(column as u32))
                .expect("a coupled column is in the closure")
    }

    fn map(&self, pair: usize) -> &[u32] {
        &self.maps[self.map_starts[pair]..self.map_starts[pair + 1]]
    }

    /// Bounds at the end of a step of the errors that the sources cause: for
    /// every pair (row, column) and every epsilon order the bound of a defect of
    /// the row, integrated over the step, when the column stands for a separate
    /// solution. As the componentwise propagation, from zero.
    fn carried(&self, count: usize, step: &StepView<'_>, sources: &[f64]) -> Vec<f64> {
        let integrals = step.growth.integrals();
        let mut ends = vec![0.0; self.pairs() * count];
        // Suprema over the step, for the couplings.
        let mut suprema = vec![0.0; self.pairs() * count];
        let mut collected = Vec::new();
        for e in 0..count {
            for (index, block) in step.blocks.blocks.iter().enumerate() {
                // The members of a block depend on the same columns.
                let own = self.columns[block[0]].len();
                collected.clear();
                collected.resize(block.len() * own, 0.0);
                for (&row, collected) in block.iter().zip(collected.chunks_exact_mut(own)) {
                    let start = self.starts[row];
                    for (place, source) in collected.iter_mut().enumerate() {
                        *source = sources[(start + place) * count + e];
                    }
                    for position in step.rows[row].clone() {
                        let exact = &step.connection.positions[position];
                        if exact.order > e {
                            break;
                        }
                        let integral = integrals[position];
                        if integral == 0.0
                            || (exact.order == 0 && step.blocks.block_of[exact.column] == index)
                        {
                            continue;
                        }
                        let source = self.starts[exact.column] * count + e - exact.order;
                        for (offset, &place) in
                            self.map(self.position_pairs[position]).iter().enumerate()
                        {
                            collected[place as usize] +=
                                mul_up(integral, suprema[source + offset * count]);
                        }
                    }
                }
                match step.growth.arising(index) {
                    None => {
                        for (&row, collected) in block.iter().zip(collected.chunks_exact(own)) {
                            for (place, &bound) in collected.iter().enumerate() {
                                let target = (self.starts[row] + place) * count + e;
                                ends[target] = bound;
                                suprema[target] = bound;
                            }
                        }
                    }
                    Some((late, any)) => {
                        let size = block.len();
                        for (i, &row) in block.iter().enumerate() {
                            for place in 0..own {
                                let (mut end, mut supremum) = (0.0, 0.0);
                                for j in 0..size {
                                    let source = collected[j * own + place];
                                    end += mul_up(late[i * size + j], source);
                                    supremum += mul_up(any[i * size + j], source);
                                }
                                let target = (self.starts[row] + place) * count + e;
                                ends[target] = end;
                                suprema[target] = supremum;
                            }
                        }
                    }
                }
            }
        }
        ends
    }
}

/// What a propagator needs of one step besides its couplings.
pub(super) struct StepView<'a> {
    pub(super) connection: &'a ExactConnection,
    /// Positions of every row.
    pub(super) rows: &'a [Range<usize>],
    pub(super) blocks: &'a Blocks,
    pub(super) growth: &'a StepGrowth,
    /// Length of the step in the chart variable.
    pub(super) span: f64,
    /// Its powers, one for every coefficient of the couplings.
    pub(super) powers: &'a [f64],
    pub(super) ratio: f64,
    /// Bounds at the start of the step, by epsilon order and row: what the
    /// propagator will be applied to.
    pub(super) bounds: &'a [f64],
}

/// A propagator over one or more charts: for every pair (row, column) of the
/// closure and every difference of epsilon orders a complex number, as real and
/// imaginary part, and a bound of its error.
#[derive(Clone)]
pub(super) struct SignedPropagator {
    count: usize,
    /// `2 count` numbers per pair.
    values: Vec<f64>,
    /// `count` bounds per pair.
    errors: Vec<f64>,
}

/// One coupling of a chart for the propagator.
pub(super) struct SignedCoupling<'a, N> {
    pub(super) row: usize,
    pub(super) column: usize,
    pub(super) order: usize,
    pub(super) imaginary: bool,
    pub(super) series: &'a [N],
    pub(super) bound: CouplingBound,
}

struct Entry {
    /// The pair that the coupling connects.
    pair: usize,
    order: usize,
    imaginary: bool,
    /// Bound of the difference between the entry and its series.
    uncertain: f64,
}

/// The couplings of one chart in binary64.
struct SignedChart {
    count: usize,
    rows: Vec<Range<usize>>,
    entries: Vec<Entry>,
    /// `order` coefficients of every entry.
    series: Vec<f64>,
    /// Sums of the moduli of the terms from the one of the same index, and a
    /// zero: `order + 1` numbers per entry.
    suffixes: Vec<f64>,
    order: usize,
}

/// A propagator at one Taylor order.
struct Trial {
    propagator: SignedPropagator,
    /// Share of the truncation in its errors.
    truncation: Vec<f64>,
}

impl SignedChart {
    fn new<'a, N: 'a>(
        closure: &Closure,
        count: usize,
        couplings: impl Iterator<Item = SignedCoupling<'a, N>>,
        to_f64: impl Fn(&N) -> f64,
        magnitude: impl Fn(&N) -> f64,
        powers: &[f64],
    ) -> Option<Self> {
        let mut rows = vec![0..0; closure.columns.len()];
        let mut entries = Vec::new();
        let mut series = Vec::new();
        let mut suffixes = Vec::new();
        let mut order = 0;
        for coupling in couplings {
            let range: &mut Range<usize> = &mut rows[coupling.row];
            if range.start == range.end {
                *range = entries.len()..entries.len();
            }
            range.end += 1;
            order = coupling.series.len();
            let mut uncertain = coupling.bound.uncertain;
            let start = suffixes.len();
            for (value, &power) in coupling.series.iter().zip(powers) {
                let number = to_f64(value);
                if !number.is_finite() {
                    return None;
                }
                if number.abs() < f64::MIN_POSITIVE {
                    // Too small for binary64: part of the uncertainty.
                    uncertain += magnitude(value);
                    series.push(0.0);
                    suffixes.push(0.0);
                } else {
                    series.push(number);
                    suffixes.push(mul_up(number.abs(), power));
                }
            }
            suffixes.push(0.0);
            for index in (start..suffixes.len() - 1).rev() {
                suffixes[index] += suffixes[index + 1];
            }
            entries.push(Entry {
                pair: closure.pair(coupling.row, coupling.column),
                order: coupling.order,
                imaginary: coupling.imaginary,
                uncertain,
            });
        }
        Some(Self {
            count,
            rows,
            entries,
            series,
            suffixes,
            order,
        })
    }

    /// Extend the Taylor coefficients of the propagator through `order`, one
    /// array per order.
    fn extend(&self, closure: &Closure, taylor: &mut Vec<Vec<f64>>, order: usize) {
        let width = 2 * self.count;
        let pairs = closure.pairs();
        if taylor.is_empty() {
            taylor.push(SignedPropagator::identity(closure, self.count).values);
        }
        for k in taylor.len() - 1..order {
            let mut next = vec![0.0; pairs * width];
            for (row, entries_of) in self.rows.iter().enumerate() {
                let own = closure.columns[row].len();
                let mut sums = [vec![0.0; own * width], vec![0.0; own * width]];
                for index in entries_of.clone() {
                    let entry = &self.entries[index];
                    let column = closure.columns[row][entry.pair - closure.starts[row]] as usize;
                    let map = closure.map(entry.pair);
                    let start = closure.starts[column];
                    let first = &closure.first[start..start + map.len()];
                    let target = &mut sums[usize::from(entry.imaginary)];
                    let series = &self.series[index * self.order..(index + 1) * self.order];
                    for (l, &a) in series.iter().take(k + 1).enumerate() {
                        if a == 0.0 {
                            continue;
                        }
                        let source = &taylor[k - l][start * width..(start + map.len()) * width];
                        for ((&place, source), &first) in
                            map.iter().zip(source.chunks_exact(width)).zip(first)
                        {
                            // Epsilon orders at which the column reaches the
                            // row through this coupling.
                            let lowest = first + entry.order;
                            if lowest >= self.count {
                                continue;
                            }
                            let place = place as usize * width;
                            let target = &mut target[place + 2 * lowest..place + width];
                            for (t, s) in target.iter_mut().zip(&source[2 * first..]) {
                                *t += a * s;
                            }
                        }
                    }
                }
                // Real couplings and i times the imaginary ones.
                let [real, imaginary] = sums;
                let scale = 1.0 / (k + 1) as f64;
                let start = closure.starts[row] * width;
                for (index, target) in next[start..start + own * width].iter_mut().enumerate() {
                    *target = scale
                        * if index % 2 == 0 {
                            real[index] - imaginary[index + 1]
                        } else {
                            real[index] + imaginary[index - 1]
                        };
                }
            }
            taylor.push(next);
        }
    }

    /// The propagator from its Taylor coefficients, `None` outside the
    /// binary64 range.
    fn propagator(
        &self,
        closure: &Closure,
        step: &StepView<'_>,
        taylor: &[Vec<f64>],
    ) -> Option<Trial> {
        let count = self.count;
        let pairs = closure.pairs();
        let order = taylor.len() - 1;
        let powers = span_powers(step.span, order + 1);
        // Values at the end of the step, moduli of the terms and their sums.
        let mut values = vec![0.0; pairs * 2 * count];
        let mut moduli = Vec::with_capacity(order + 1);
        let mut sums = vec![0.0; pairs * count];
        // The powers for the values are not raised below the binary64 range, as those of
        // the moduli are: that would count as terms of a sign.
        let mut signed_power = 1.0;
        for (coefficients, &power) in taylor.iter().zip(&powers) {
            let mut terms = vec![0.0; pairs * count];
            for (((value, pair), term), sum) in values
                .chunks_exact_mut(2)
                .zip(coefficients.chunks_exact(2))
                .zip(&mut terms)
                .zip(&mut sums)
            {
                value[0] += pair[0] * signed_power;
                value[1] += pair[1] * signed_power;
                *term = mul_up(pair[0].hypot(pair[1]), power);
                *sum += *term;
            }
            moduli.push(terms);
            signed_power *= step.span;
        }
        // Bounds of the defects over the step, times its length.
        let mut truncation = vec![0.0; pairs * count];
        let mut rounding = vec![0.0; pairs * count];
        for (row, entries_of) in self.rows.iter().enumerate() {
            // Multiply-adds of one coefficient of one entry of the row, with
            // the conversions of the couplings and the division.
            let operations = (4 * entries_of.len() * order + 64) as f64 * f64::EPSILON;
            for index in entries_of.clone() {
                let entry = &self.entries[index];
                let column = closure.columns[row][entry.pair - closure.starts[row]] as usize;
                let suffixes =
                    &self.suffixes[index * (self.order + 1)..(index + 1) * (self.order + 1)];
                let map = closure.map(entry.pair);
                let start = closure.starts[column];
                let first = &closure.first[start..start + map.len()];
                let add = |target: &mut [f64], terms: &[f64], weight: f64| {
                    if weight == 0.0 {
                        return;
                    }
                    let source = &terms[start * count..(start + map.len()) * count];
                    for ((&place, source), &first) in
                        map.iter().zip(source.chunks_exact(count)).zip(first)
                    {
                        let lowest = first + entry.order;
                        if lowest >= count {
                            continue;
                        }
                        let place = (closure.starts[row] + place as usize) * count;
                        for (t, s) in target[place + lowest..place + count]
                            .iter_mut()
                            .zip(&source[first..])
                        {
                            *t += mul_up(weight, *s);
                        }
                    }
                };
                // The recurrence leaves out the products of degree `order` and
                // above.
                for (k, terms) in moduli.iter().enumerate() {
                    let lowest = order - k;
                    let weight = suffixes[lowest.min(self.order)];
                    add(&mut truncation, terms, mul_up(weight, step.span));
                }
                let weight = mul_up(suffixes[0], operations) + entry.uncertain;
                add(&mut rounding, &sums, mul_up(weight, step.span));
            }
        }
        for bound in &mut rounding {
            *bound += UNDERFLOW;
        }
        let truncation = closure.carried(count, step, &truncation);
        let rounding = closure.carried(count, step, &rounding);
        // The evaluation of the polynomial at the end.
        let evaluation = (4 * order + 16) as f64 * f64::EPSILON;
        let errors = truncation
            .iter()
            .zip(&rounding)
            .zip(&sums)
            .map(|((a, b), sum)| a + b + evaluation * sum + UNDERFLOW)
            .collect();
        let propagator = SignedPropagator {
            count,
            values,
            errors,
        };
        propagator.is_finite().then_some(Trial {
            propagator,
            truncation,
        })
    }
}

impl SignedPropagator {
    fn identity(closure: &Closure, count: usize) -> Self {
        let mut values = vec![0.0; closure.pairs() * 2 * count];
        for row in 0..closure.columns.len() {
            values[closure.pair(row, row) * 2 * count] = 1.0;
        }
        Self {
            count,
            values,
            errors: vec![0.0; closure.pairs() * count],
        }
    }

    /// The propagator over a step from the series of the couplings, ordered by
    /// row. `None` when it would take too long or leaves the binary64 range.
    pub(super) fn new<'a, N: 'a>(
        closure: &Closure,
        count: usize,
        couplings: impl Iterator<Item = SignedCoupling<'a, N>>,
        to_f64: impl Fn(&N) -> f64,
        magnitude: impl Fn(&N) -> f64,
        step: &StepView<'_>,
    ) -> Option<Self> {
        let (lowest, beyond) = ORDERS;
        let highest = step.powers.len() + beyond;
        let chart = SignedChart::new(closure, count, couplings, to_f64, magnitude, step.powers)?;
        let estimate = (PROPAGATOR_DIGITS / -step.ratio.max(1e-300).log10()).ceil();
        let mut order = 1 + estimate.clamp(0.0, 1e3) as usize;
        let mut best = None;
        let mut taylor = Vec::new();
        loop {
            order = order.clamp(lowest, highest);
            if closure.work * (order * order) as f64 / 2.0 > MAX_WORK {
                return best;
            }
            chart.extend(closure, &mut taylor, order);
            let Some(trial) = chart.propagator(closure, step, &taylor) else {
                return best;
            };
            if order == highest || trial.is_sharp(closure, step.bounds) {
                return Some(trial.propagator);
            }
            best = Some(trial.propagator);
            order += order.div_ceil(2);
        }
    }

    /// The moduli of the propagator with its error bounds.
    fn moduli(&self) -> Nonnegative {
        Nonnegative {
            count: self.count,
            values: self
                .values
                .chunks_exact(2)
                .zip(&self.errors)
                .map(|(value, error)| value[0].hypot(value[1]) + error)
                .collect(),
        }
    }

    /// `self * other`: first `other`, then `self`.
    fn product(&self, closure: &Closure, other: &Self) -> Self {
        let count = self.count;
        let width = 2 * count;
        let mut values = vec![0.0; self.values.len()];
        for (row, columns) in closure.columns.iter().enumerate() {
            let start = closure.starts[row];
            let target = &mut values[start * width..(start + columns.len()) * width];
            for (place, &column) in columns.iter().enumerate() {
                let pair = start + place;
                let left = &self.values[pair * width..(pair + 1) * width];
                if left.iter().all(|&x| x == 0.0) {
                    continue;
                }
                let map = closure.map(pair);
                let first = closure.starts[column as usize];
                let right = &other.values[first * width..(first + map.len()) * width];
                let lowest = closure.first[pair];
                let rest = &closure.first[first..first + map.len()];
                for ((&place, right), &first) in map.iter().zip(right.chunks_exact(width)).zip(rest)
                {
                    let target = &mut target[place as usize * width..][..width];
                    for k in lowest..count.saturating_sub(first) {
                        let (a, b) = (left[2 * k], left[2 * k + 1]);
                        for (target, right) in target[2 * (k + first)..]
                            .chunks_exact_mut(2)
                            .zip(right[2 * first..].chunks_exact(2))
                        {
                            target[0] += a * right[0] - b * right[1];
                            target[1] += a * right[1] + b * right[0];
                        }
                    }
                }
            }
        }
        // |Q| E_U + E_Q (|U| + E_U), and the rounding of the product: at most
        // two products and sums for every column and epsilon order.
        let left = self.moduli();
        let right = other.moduli();
        let error = |values: &[f64]| Nonnegative {
            count,
            values: values.to_vec(),
        };
        let first = left.product(closure, &error(&other.errors));
        let second = error(&self.errors).product(closure, &right);
        let rounding = left.product(closure, &right);
        let operations = (4 * closure.longest * count + 32) as f64 * f64::EPSILON;
        let errors = first
            .values
            .iter()
            .zip(&second.values)
            .zip(&rounding.values)
            .map(|((a, b), c)| a + b + mul_up(operations, *c) + UNDERFLOW)
            .collect();
        Self {
            count,
            values,
            errors,
        }
    }

    /// `sum + (|self| + errors) vector` for bounds by epsilon order and row.
    fn apply_moduli(&self, closure: &Closure, vector: &[f64], sum: &mut [f64]) {
        apply(closure, self.count, &self.moduli().values, vector, sum);
    }

    fn is_finite(&self) -> bool {
        self.values
            .iter()
            .chain(&self.errors)
            .all(|x| x.is_finite())
    }
}

impl Trial {
    /// Whether the truncation errors matter little for the bounds that the
    /// propagator is applied to, next to the bounds and to the rounding errors.
    fn is_sharp(&self, closure: &Closure, bounds: &[f64]) -> bool {
        let count = self.propagator.count;
        let applied = |weights: &[f64]| {
            let mut sum = vec![0.0; bounds.len()];
            apply(closure, count, weights, bounds, &mut sum);
            sum
        };
        let total = applied(&self.propagator.moduli().values);
        let truncation = applied(&self.truncation);
        truncation
            .iter()
            .zip(&total)
            .all(|(truncation, total)| *truncation <= TRUNCATION_SHARE * total)
            || {
                // Cancellations below the rounding of binary64 need no more.
                let errors = applied(&self.propagator.errors);
                truncation
                    .iter()
                    .zip(&total)
                    .zip(&errors)
                    .all(|((truncation, total), errors)| {
                        *truncation <= TRUNCATION_SHARE * total || *truncation <= 0.5 * errors
                    })
            }
    }
}

/// `sum + weights vector` for bounds by epsilon order and row.
fn apply(closure: &Closure, count: usize, weights: &[f64], vector: &[f64], sum: &mut [f64]) {
    let n = closure.columns.len();
    for (row, columns) in closure.columns.iter().enumerate() {
        for (place, &column) in columns.iter().enumerate() {
            let pair = closure.starts[row] + place;
            let weights = &weights[pair * count..(pair + 1) * count];
            for (k, &weight) in weights.iter().enumerate() {
                if weight == 0.0 {
                    continue;
                }
                for e in k..count {
                    sum[e * n + row] += mul_up(weight, vector[(e - k) * n + column as usize]);
                }
            }
        }
    }
}

/// A nonnegative matrix on the pairs of the closure, graded like a propagator.
struct Nonnegative {
    count: usize,
    values: Vec<f64>,
}

impl Nonnegative {
    fn product(&self, closure: &Closure, other: &Self) -> Self {
        let count = self.count;
        let mut values = vec![0.0; self.values.len()];
        for (row, columns) in closure.columns.iter().enumerate() {
            let start = closure.starts[row];
            let target = &mut values[start * count..(start + columns.len()) * count];
            for (place, &column) in columns.iter().enumerate() {
                let pair = start + place;
                let left = &self.values[pair * count..(pair + 1) * count];
                let map = closure.map(pair);
                let first = closure.starts[column as usize];
                let right = &other.values[first * count..(first + map.len()) * count];
                let lowest = closure.first[pair];
                let rest = &closure.first[first..first + map.len()];
                for ((&place, right), &first) in map.iter().zip(right.chunks_exact(count)).zip(rest)
                {
                    let target = &mut target[place as usize * count..][..count];
                    for k in lowest..count.saturating_sub(first) {
                        let a = left[k];
                        for (t, r) in target[k + first..].iter_mut().zip(&right[first..]) {
                            *t += a * r;
                        }
                    }
                }
            }
        }
        Self { count, values }
    }
}

/// Error bounds along a path from signed propagators.
pub(super) struct SignedState {
    /// Bounds at the start of the window, with and without the inherited
    /// boundary errors.
    start: [Vec<f64>; 2],
    /// Propagators of the charts of the window and the errors that entered in
    /// each, as bounds at its end, with and without the inherited errors. The
    /// errors of the propagators themselves are among them.
    charts: Vec<(SignedPropagator, [Vec<f64>; 2])>,
    /// Product of the propagators of the window.
    forward: Option<SignedPropagator>,
    /// Componentwise bounds of what the errors of the propagators of the
    /// window have led to so far.
    drift: [Vec<f64>; 2],
}

/// The smaller of two bounds for every coefficient; a NaN of the first stays.
pub(super) fn smaller(bounds: &mut [Vec<f64>; 2], other: [Vec<f64>; 2]) {
    for (bounds, other) in bounds.iter_mut().zip(other) {
        for (bound, other) in bounds.iter_mut().zip(other) {
            if other < *bound {
                *bound = other;
            }
        }
    }
}

impl SignedState {
    pub(super) fn new(start: [Vec<f64>; 2]) -> Self {
        Self {
            drift: start.each_ref().map(|start| vec![0.0; start.len()]),
            start,
            charts: Vec::new(),
            forward: None,
        }
    }

    /// Bounds at the end of the last chart, with and without the inherited
    /// errors: what the window started with through the product of its
    /// propagators, and everything since then, the errors of the propagators
    /// included, componentwise.
    pub(super) fn current(
        &self,
        closure: &Closure,
        componentwise: &[Vec<f64>; 2],
    ) -> [Vec<f64>; 2] {
        let Some(forward) = &self.forward else {
            return self.start.clone();
        };
        [0, 1].map(|version| {
            let mut sum = componentwise[1].clone();
            forward.apply_moduli(closure, &self.start[version], &mut sum);
            for ((sum, bound), drift) in sum
                .iter_mut()
                .zip(&componentwise[version])
                .zip(&self.drift[version])
            {
                *sum = nan_min((*sum + drift) * (1.0 + 1e-12), *bound);
            }
            sum
        })
    }

    /// Add a chart with the errors that entered in it. `before` are the bounds
    /// at its start from [`Self::current`] and `componentwise` those at its end,
    /// with which a chart without a propagator continues; `carry` carries bounds
    /// across it componentwise.
    pub(super) fn push(
        &mut self,
        closure: &Closure,
        propagator: Option<SignedPropagator>,
        entered: &[f64],
        before: &[Vec<f64>; 2],
        componentwise: &[Vec<f64>; 2],
        carry: impl Fn(&[f64]) -> Vec<f64>,
    ) {
        let Some(mut propagator) = propagator else {
            self.restart(componentwise.clone());
            return;
        };
        // The errors of the propagator act on what it is applied to; its
        // values then count as exact. What the window started with and the product
        // of the propagators so far differ by the drift: they act on that product too.
        let entered = [0, 1].map(|version| {
            let errors = |bounds: &[f64]| {
                let mut sum = vec![0.0; entered.len()];
                apply(
                    closure,
                    propagator.count,
                    &propagator.errors,
                    bounds,
                    &mut sum,
                );
                sum
            };
            let mut drift = carry(&self.drift[version]);
            let mut sum = errors(&before[version]);
            let more = errors(&self.drift[version]);
            for (((drift, sum), more), entered) in
                drift.iter_mut().zip(&mut sum).zip(more).zip(entered)
            {
                *drift += *sum + more;
                *sum += entered;
            }
            self.drift[version] = drift;
            sum
        });
        propagator.errors.fill(0.0);
        self.charts.push((propagator, entered));
        if self.charts.len() >= WINDOW {
            let mut start = componentwise.clone();
            smaller(&mut start, self.bounds(closure));
            self.restart(start);
            return;
        }
        let (last, _) = self.charts.last().expect("a chart was added");
        self.forward = Some(match &self.forward {
            None => last.clone(),
            Some(forward) => last.product(closure, forward),
        });
    }

    fn restart(&mut self, start: [Vec<f64>; 2]) {
        for drift in &mut self.drift {
            drift.fill(0.0);
        }
        self.start = start;
        self.charts.clear();
        self.forward = None;
    }

    /// Bounds at the end of the last chart, with and without the inherited
    /// errors: every chart's errors through the product of the later
    /// propagators.
    pub(super) fn bounds(&self, closure: &Closure) -> [Vec<f64>; 2] {
        let mut totals = [0, 1].map(|_| vec![0.0; self.start[0].len()]);
        let mut product: Option<SignedPropagator> = None;
        for (propagator, entered) in self.charts.iter().rev() {
            product = Some(match &product {
                None => {
                    for (total, entered) in totals.iter_mut().zip(entered) {
                        for (sum, value) in total.iter_mut().zip(entered) {
                            *sum += value;
                        }
                    }
                    propagator.clone()
                }
                Some(later) => {
                    for (total, entered) in totals.iter_mut().zip(entered) {
                        later.apply_moduli(closure, entered, total);
                    }
                    later.product(closure, propagator)
                }
            });
        }
        for (total, start) in totals.iter_mut().zip(&self.start) {
            match &product {
                None => {
                    for (sum, value) in total.iter_mut().zip(start) {
                        *sum += value;
                    }
                }
                Some(product) => product.apply_moduli(closure, start, total),
            }
            for value in total {
                *value *= 1.0 + 1e-12;
            }
        }
        totals
    }
}

/// Minimum of two bounds that keeps a NaN instead of dropping it.
fn nan_min(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}

#[cfg(test)]
mod tests {
    use super::super::chart::Run;
    use super::super::series::Numbers;
    use super::*;
    use crate::ComplexFloat as C;

    fn atom(text: &str) -> Atom {
        Atom::parse(text, "propagator_tests", Default::default()).unwrap()
    }
    fn symbol(text: &str) -> Symbol {
        match atom(text).as_view() {
            AtomView::Var(v) => v.get_symbol(),
            _ => unreachable!(),
        }
    }

    fn kernel(rows: &[Vec<String>], orders: usize) -> AlgebraicKernel {
        let system = AlgebraicKinematicSystem {
            epsilon: symbol("eps"),
            derivatives: BTreeMap::from([(
                symbol("x"),
                rows.iter()
                    .map(|row| row.iter().map(|a| atom(a)).collect())
                    .collect(),
            )]),
            roots: Vec::new(),
        };
        AlgebraicKernel::new(&system, orders, 1, &RunContext::default()).unwrap()
    }

    /// The first chart of the path from zero to `end`, for errors of the first component
    /// alone or for a solution: where it ends and its propagator.
    fn first_chart<A: RealArithmetic>(
        ar: A,
        kernel: &AlgebraicKernel,
        end: &Rational,
        count: usize,
        solution: bool,
        max_order: usize,
    ) -> (Rational, SignedPropagator) {
        let context = RunContext::default();
        let segment = Segment::new(
            &kernel.connection,
            &[Rational::zero()],
            std::slice::from_ref(end),
            count,
            &context,
        )
        .unwrap();
        let singularities = singularities_of(&segment, &context).unwrap();
        let numbers = Numbers::new(ar, kernel, &segment);
        let size = kernel.dimension() * count;
        let floor = std::cell::Cell::new(0.0);
        let run = Run {
            numbers: &numbers,
            count,
            singularities: &singularities,
            active: &vec![solution; size],
            budget: 1e-18,
            max_order,
            rounding_floor: &floor,
            last: std::cell::Cell::new(None),
            reserve: std::cell::Cell::new(3.0),
            steps: &Steps::new(1000),
        };
        let states = numbers.initial_states(None).unwrap();
        let mut bounds = vec![f64::from(u8::from(solution)); size];
        bounds[0] = 1.0;
        let (next, accepted) = run
            .step(
                &Rational::zero(),
                &vec![(ar.one(), ar.one()); size],
                &bounds,
                &states,
                &mut KernelDiagnostics::default(),
                &context,
            )
            .unwrap();
        (next, accepted.propagator.unwrap())
    }

    /// The propagator of one chart over the whole path from zero to `end`.
    fn one_chart(kernel: &AlgebraicKernel, end: &Rational, count: usize) -> SignedPropagator {
        let (next, propagator) = first_chart(DoubleDouble, kernel, end, count, true, 80);
        assert!(next.is_one(), "more than one chart");
        propagator
    }

    /// Powers of a short step below the binary64 range: those of the moduli are raised to
    /// its smallest normal number, those of the signed terms are not.
    #[test]
    fn signed_terms_keep_the_powers_of_a_short_step() {
        // The last component makes the step short.
        let coupling = format!("{}*x^63", Integer::from(2).pow(511));
        let kernel = kernel(
            &rows(&[
                &["0", "0", "0", "0"],
                &[&coupling, "0", "0", "0"],
                &["1/32", &format!("-{coupling}"), "0", "0"],
                &["0", "0", "0", "1400+1/(x+4)"],
            ]),
            1,
        );
        let ar = Precision::decimal(200).unwrap();
        let (next, propagator) = first_chart(ar, &kernel, &Rational::one(), 1, false, 200);
        let h = Rational::from((1, 256));
        assert_eq!(next, h);
        let closure = kernel.closure(1).unwrap();
        let pair = closure.pair(2, 0);
        // h / 32 - (2^511)^2 h^128 / (64 128)
        let power = &Rational::from(Integer::from(2).pow(1022)) * &h.pow(128);
        let exact = &(&h / &Rational::from(32)) - &(&power / &Rational::from(64 * 128));
        let (value, error) = (propagator.values[2 * pair], propagator.errors[pair]);
        let difference = (&Rational::try_from(value).unwrap() - &exact)
            .to_f64()
            .abs();
        assert!(difference <= error && error < 1e-10, "{value:e} {error:e}");
    }

    /// The errors of a propagator act on the product of the earlier ones, which can exceed
    /// the bounds of the errors that it stands for.
    #[test]
    fn drifts_include_the_errors_of_drifts() {
        let closure = Closure::new(
            &[vec![(0, 0), (1, 0)], vec![(0, 0), (1, 0)], vec![(2, 0)]],
            1,
        );
        let closure = closure.unwrap();
        let propagator = |entries: &[(usize, usize, f64, f64)]| {
            let mut result = SignedPropagator::identity(&closure, 1);
            result.values.fill(0.0);
            for &(row, column, value, error) in entries {
                let pair = closure.pair(row, column);
                result.values[2 * pair] = value;
                result.errors[pair] = error;
            }
            result
        };
        // The exact propagators are diag(1, 0, 0), and so are the bounds.
        let m = 1e8;
        let charts = [
            propagator(&[(0, 0, 1.0, 0.0), (1, 0, m, m)]),
            propagator(&[(0, 0, 1.0, 0.0), (0, 1, -1.0 / m, 1.0 / m)]),
            propagator(&[(0, 0, 0.0, 1.0)]),
        ];
        let componentwise = [vec![1.0, 0.0, 0.0], vec![0.0; 3]];
        let mut state = SignedState::new(componentwise.clone());
        for chart in charts {
            let before = state.current(&closure, &componentwise);
            assert!(before[0][0] >= 1.0, "{before:?}");
            state.push(
                &closure,
                Some(chart),
                &[0.0; 3],
                &before,
                &componentwise,
                |bounds| vec![bounds[0], 0.0, 0.0],
            );
            assert!(state.bounds(&closure)[0][0] >= 1.0);
        }
    }

    /// Every entry of the propagator lies within its error of the solution
    /// that starts from a unit vector.
    fn check(rows: &[Vec<String>], end: (i64, i64), count: usize, sharp: f64, what: &str) {
        let kernel = kernel(rows, count);
        let end = Rational::from(end);
        let propagator = one_chart(&kernel, &end, count);
        let closure = kernel.closure(count).unwrap();
        let p = Precision { bits: 300 };
        let (start, end) = (
            BTreeMap::from([(symbol("x"), Atom::new())]),
            BTreeMap::from([(symbol("x"), Atom::num(end))]),
        );
        let n = kernel.dimension();
        let options = FlowOptions {
            digits: 30,
            guard_digits: 20,
            series_order: 80,
            ..Default::default()
        };
        for column in 0..n {
            let mut values = vec![vec![Ring::zero(p); n]; count];
            values[0][column] = p.i(1);
            let errors = vec![vec![Float::with_val(64, 0); n]; count];
            let exact = kernel
                .transport(
                    &KernelRequest::new(&start, &end, None, &values, &errors, 80)
                        .with_complete_errors(true),
                    &options,
                    &RunContext::default(),
                )
                .unwrap();
            for row in 0..n {
                let Ok(place) = closure.columns[row].binary_search(&(column as u32)) else {
                    assert!(
                        exact
                            .coefficients
                            .iter()
                            .all(|order| p.norm(&order[row]).is_zero())
                    );
                    continue;
                };
                let pair = closure.starts[row] + place;
                for e in 0..count {
                    let index = pair * count + e;
                    let value = C::new(
                        Float::with_val(300, propagator.values[2 * index]),
                        Float::with_val(300, propagator.values[2 * index + 1]),
                    );
                    let error = propagator.errors[index];
                    let difference =
                        p.norm(&Arithmetic::sub(p, &value, &exact.coefficients[e][row]));
                    let difference = difference.to_f64();
                    assert!(
                        difference <= error,
                        "{what}: ({row}, {column}) at order {e}: {difference:e} {error:e}"
                    );
                    if e < closure.first[pair] {
                        assert!(difference == 0.0);
                    }
                    assert!(
                        error <= sharp,
                        "{what}: ({row}, {column}) at order {e}: error {error:e}"
                    );
                }
            }
        }
    }

    fn rows(text: &[&[&str]]) -> Vec<Vec<String>> {
        text.iter()
            .map(|row| row.iter().map(|a| (*a).to_owned()).collect())
            .collect()
    }

    #[test]
    fn propagators_lie_within_their_errors_of_the_exact_ones() {
        // A chain of integrals, at one and at successive epsilon orders.
        let chain = |rate: &str| {
            (0..12)
                .map(|i| {
                    (0..12)
                        .map(|j| {
                            if i == j + 1 {
                                rate.to_owned()
                            } else {
                                "0".into()
                            }
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        check(&chain("7"), (1, 1), 1, 0.1, "chain");
        check(&chain("eps*5/(x+6)"), (1, 1), 12, 0.1, "epsilon chain");
        // A block whose large entries cancel, and an integral over it.
        check(
            &rows(&[
                &["100", "-10001/(1+x)", "0"],
                &["(1+x)", "-100+1/(1+x)", "0"],
                &["eps", "eps/(x-3)", "1/(x+2)"],
            ]),
            (1, 5),
            3,
            // Of entries of 10^4.
            100.0,
            "cancelling block",
        );
        // Imaginary and complex entries, poles and powers of epsilon.
        check(
            &rows(&[
                &["𝑖*3+1/(x-2)", "eps*𝑖/(x+3)", "0", "0"],
                &["(2-𝑖)*x", "-5/(x+4)+eps", "eps^2*x^7", "0"],
                &["1/(x^2+9)", "eps*(1+𝑖*x)", "eps/(x-2)", "𝑖"],
                &["0", "x/(x^2+9)", "-𝑖+eps", "3*x"],
            ]),
            (2, 5),
            4,
            0.1,
            "complex couplings",
        );
        // A coupling whose first Taylor coefficients vanish.
        check(
            &rows(&[&["0", "0"], &["3*x^19", "0"]]),
            (1, 1),
            1,
            0.1,
            "high power",
        );
    }

    #[test]
    fn large_closures_have_no_propagators() {
        let dense = |n: usize| {
            (0..n)
                .map(|_| (0..n).map(|column| (column, 0)).collect::<Vec<_>>())
                .collect::<Vec<_>>()
        };
        assert!(Closure::new(&dense(40), 5).is_some());
        assert!(Closure::new(&dense(300), 5).is_none());
        // A long chain of integrals.
        let chain = (0..2000)
            .map(|i| if i == 0 { Vec::new() } else { vec![(i - 1, 1)] })
            .collect::<Vec<_>>();
        assert!(Closure::new(&chain, 5).is_none());
    }

    /// Without the propagators the componentwise bounds alone are valid.
    #[test]
    fn kernels_without_a_closure_use_componentwise_bounds() {
        let mut kernel = kernel(
            &rows(&[
                &["-1/(2*(x+1))", "1/(2*(x+1)*(2-x))", "0"],
                &["-1/(2*(x+1))", "1/(2*(x+1))", "0"],
                &["eps", "0", "eps/(x-2)"],
            ]),
            2,
        );
        kernel.closures = (0..2).map(|_| std::sync::OnceLock::from(None)).collect();
        let p = Precision { bits: 300 };
        let (start, end) = (
            BTreeMap::from([(symbol("x"), Atom::new())]),
            BTreeMap::from([(symbol("x"), Atom::num((19, 10)))]),
        );
        let values = vec![vec![p.i(1); 3]; 2];
        let errors = vec![vec![Float::with_val(64, 1e-22); 3]; 2];
        let run = |values: &[Vec<C>], errors: &[Vec<Float>], options: &FlowOptions| {
            kernel
                .transport(
                    &KernelRequest::new(&start, &end, None, values, errors, 80)
                        .with_complete_errors(true),
                    options,
                    &RunContext::default(),
                )
                .unwrap()
        };
        let options = |digits, guard_digits| FlowOptions {
            digits,
            guard_digits,
            series_order: 80,
            ..Default::default()
        };
        let solution = run(&values, &errors, &options(16, 8));
        assert!(solution.diagnostics.steps > 3);
        let none = vec![vec![Float::with_val(64, 0); 3]; 2];
        for direction in 0..6 {
            let mut moved = values.clone();
            let target = &mut moved[direction / 3][direction % 3];
            *target = Ring::add(p, target, &p.parse("1e-22", "0").unwrap());
            let other = run(&moved, &none, &options(40, 20));
            for (e, row) in other.coefficients.iter().enumerate() {
                for (i, value) in row.iter().enumerate() {
                    let difference =
                        p.norm(&Arithmetic::sub(p, value, &solution.coefficients[e][i]));
                    assert!(difference <= solution.errors[e][i], "{e} {i}");
                }
            }
        }
    }
}
