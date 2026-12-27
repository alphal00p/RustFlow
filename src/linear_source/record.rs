//! The elimination modulo a prime that fixes pivots, order and classes.
//!
//! All numbers are residues at two points and two lane values at once. Two
//! passes: the first goes through the rows in the order of the unknowns and
//! keeps those that the targets need; the second eliminates these rows in the
//! order that creates the fewest new entries.
use super::program::Program;
use crate::{Error, Result};
use std::collections::{BTreeSet, BinaryHeap};
use symbolica::domains::{
    Field, Ring, RingOps,
    finite_field::{FiniteFieldElement, Zp64},
};

/// The prime `2^62 - 57`.
pub(crate) const PRIME: u64 = (1 << 62) - 57;
/// The primes of every control: that of the record, and `2^61 - 1`. The second one
/// sees what vanishes modulo the first only.
pub(crate) const PRIMES: [u64; 2] = [PRIME, (1 << 61) - 1];

pub(crate) type Residue = FiniteFieldElement<u64>;
/// Values at (point 1, lane 1), (point 1, lane 2), (point 2, lane 1),
/// (point 2, lane 2).
pub(crate) type Residues = [Residue; 4];
type SparseRow = Vec<(u32, Residues)>;

/// What a number depends on, one bit for the lane and one for the point.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
#[repr(u8)]
pub(crate) enum Class {
    Constant,
    Lane,
    Point,
    Both,
}

impl Class {
    pub(crate) fn of(x: &Residues) -> Self {
        Self::from_bits(x[0] != x[1] || x[2] != x[3], x[0] != x[2] || x[1] != x[3])
    }

    fn from_bits(lane: bool, point: bool) -> Self {
        [Self::Constant, Self::Lane, Self::Point, Self::Both]
            [usize::from(lane) + 2 * usize::from(point)]
    }

    /// The class of a product or a sum.
    pub(crate) fn with(self, other: Self) -> Self {
        let bits = self as u8 | other as u8;
        Self::from_bits(bits & 1 != 0, bits & 2 != 0)
    }
}

/// No row, or no column.
const NONE: u32 = u32::MAX;

/// A system modulo the prime.
pub(crate) struct ModularSystem {
    pub field: Zp64,
    /// Rows by unknown; the unknowns of a row are different.
    pub rows: Vec<SparseRow>,
    pub targets: Vec<SparseRow>,
    /// Position of every unknown in the order; the highest is eliminated first.
    pub rank: Vec<u32>,
    /// The free unknowns, also as a mark of every unknown.
    pub free_list: Vec<u32>,
    pub free: Vec<bool>,
}

/// A pivot row of the first pass, divided by its pivot, which is not stored.
struct PivotRow {
    /// Number of the row in the system.
    row: u32,
    /// Entries by rank.
    entries: Vec<(u32, Residue)>,
    /// Pivot rows that were subtracted.
    used: Vec<u32>,
}

/// Result of [`ModularSystem::first_pass`]: the rows by their highest unknown.
pub(crate) struct FirstPass {
    pivots: Vec<PivotRow>,
    /// Pivot row by rank.
    pivot_of: Vec<u32>,
    /// Free unknowns that the rows express by lower free ones.
    pub dependent: Vec<u32>,
}

/// Result of [`ModularSystem::needed`].
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct Needed {
    /// Rows that the targets and words need, increasing.
    pub rows: Vec<u32>,
    /// Unknowns that the rows leave in the targets though they are not free.
    pub open: Vec<u32>,
}

/// Result of [`ModularSystem::second_pass`].
pub(crate) struct SecondPass {
    /// Row and unknown of every pivot, in the order of elimination.
    pub pivots: Vec<(u32, u32)>,
    /// For every row of the system, then every target: the pivots that were
    /// subtracted, increasing, with the class of the factor.
    pub steps: Vec<Vec<(u32, Class)>>,
    /// The rows at the moment when they became pivots, and the final targets.
    pub result: Vec<SparseRow>,
}

/// Work space of the first pass.
struct Working<'a> {
    system: &'a ModularSystem,
    /// Unknown by rank.
    by_rank: Vec<u32>,
    values: Vec<Residue>,
    /// The last row that used a value.
    seen: Vec<u32>,
    stamp: u32,
}

impl<'a> Working<'a> {
    fn new(system: &'a ModularSystem) -> Self {
        let unknowns = system.rank.len();
        let mut by_rank = vec![0; unknowns];
        for (unknown, &rank) in system.rank.iter().enumerate() {
            by_rank[rank as usize] = unknown as u32;
        }
        Self {
            system,
            by_rank,
            values: vec![system.field.zero(); unknowns],
            seen: vec![0; unknowns],
            stamp: 0,
        }
    }

    /// Subtract pivot rows from `row`: their numbers, and what is left by rank,
    /// the highest first. A row that becomes a pivot itself, and is not `full`,
    /// is reduced up to its highest unknown that is not free.
    fn reduce(
        &mut self,
        pass: &FirstPass,
        row: &[(u32, Residues)],
        q: usize,
        full: bool,
    ) -> (Vec<u32>, Vec<(u32, Residue)>) {
        let (field, values, seen) = (&self.system.field, &mut self.values, &mut self.seen);
        self.stamp += 1;
        let mut heap = BinaryHeap::new();
        for (unknown, value) in row {
            let rank = self.system.rank[*unknown as usize];
            (values[rank as usize], seen[rank as usize]) = (value[q], self.stamp);
            heap.push(rank);
        }
        let (mut used, mut rest) = (vec![], vec![]);
        while let Some(rank) = heap.pop() {
            let value = values[rank as usize];
            if field.is_zero(&value) {
                continue;
            }
            let pivot = pass.pivot_of[rank as usize];
            if pivot == NONE {
                rest.push((rank, value));
                if !full && !self.system.free[self.by_rank[rank as usize] as usize] {
                    let left = heap.drain().map(|rank| (rank, values[rank as usize]));
                    rest.extend(left.filter(|(_, value)| !field.is_zero(value)));
                }
                continue;
            }
            used.push(pivot);
            for (rank, factor) in &pass.pivots[pivot as usize].entries {
                let at = *rank as usize;
                if seen[at] != self.stamp {
                    (values[at], seen[at]) = (field.zero(), self.stamp);
                    heap.push(*rank);
                }
                field.sub_mul_assign(&mut values[at], value, *factor);
            }
        }
        (used, rest)
    }
}

impl ModularSystem {
    /// Eliminate in the order of the unknowns with the residues `q`.
    pub(crate) fn first_pass(&self, q: usize) -> FirstPass {
        let field = &self.field;
        let mut pass = FirstPass {
            pivots: vec![],
            pivot_of: vec![NONE; self.rank.len()],
            dependent: vec![],
        };
        let mut space = Working::new(self);
        let mut relations = vec![];
        for (index, row) in self.rows.iter().enumerate() {
            let (used, mut rest) = space.reduce(&pass, row, q, false);
            let Some(&(rank, value)) = rest.first() else {
                continue;
            };
            if self.free[space.by_rank[rank as usize] as usize] {
                relations.push(rest);
                continue;
            }
            let inverse = field.inv(&value);
            rest.remove(0);
            for entry in &mut rest {
                entry.1 = field.mul(entry.1, inverse);
            }
            pass.pivot_of[rank as usize] = pass.pivots.len() as u32;
            pass.pivots.push(PivotRow {
                row: index as u32,
                entries: rest,
                used,
            });
        }
        pass.dependent = self.dependent(relations, &space.by_rank);
        pass
    }

    /// The rows that the targets and the unknowns `words` need. What they leave
    /// of a word may contain unknowns that are not free.
    pub(crate) fn needed(&self, pass: &FirstPass, words: &[u32], q: usize) -> Needed {
        let mut space = Working::new(self);
        let (mut needed, mut open) = (vec![], vec![]);
        for target in &self.targets {
            let (used, rest) = space.reduce(pass, target, q, true);
            let left = rest.iter().map(|entry| space.by_rank[entry.0 as usize]);
            open.extend(left.filter(|&unknown| !self.free[unknown as usize]));
            needed.extend(used);
        }
        for &word in words {
            let word = [(word, [self.field.one(); 4])];
            needed.extend(space.reduce(pass, &word, q, true).0);
        }
        open.sort_unstable();
        open.dedup();
        let mut keep = vec![false; pass.pivots.len()];
        while let Some(pivot) = needed.pop() {
            if !std::mem::replace(&mut keep[pivot as usize], true) {
                needed.extend(&pass.pivots[pivot as usize].used);
            }
        }
        let kept = pass.pivots.iter().zip(keep).filter(|pivot| pivot.1);
        let mut rows: Vec<u32> = kept.map(|pivot| pivot.0.row).collect();
        rows.sort_unstable();
        Needed { rows, open }
    }

    /// Free unknowns that relations between free unknowns fix.
    fn dependent(&self, relations: Vec<Vec<(u32, Residue)>>, by_rank: &[u32]) -> Vec<u32> {
        let field = &self.field;
        let mut leading: Vec<Vec<(u32, Residue)>> = vec![];
        for relation in relations {
            let mut values: std::collections::BTreeMap<u32, Residue> =
                relation.into_iter().collect();
            for row in &leading {
                let Some(factor) = values.get(&row[0].0).copied() else {
                    continue;
                };
                for (rank, value) in row {
                    let entry = values.entry(*rank).or_insert(field.zero());
                    field.sub_mul_assign(entry, factor, *value);
                }
                values.retain(|_, value| !field.is_zero(value));
            }
            if let Some((_, &value)) = values.last_key_value() {
                let inverse = field.inv(&value);
                let row = values.into_iter().rev();
                leading.push(row.map(|(r, x)| (r, field.mul(x, inverse))).collect());
            }
        }
        let mut dependent: Vec<u32> = leading
            .iter()
            .map(|row| by_rank[row[0].0 as usize])
            .collect();
        dependent.sort_unstable();
        dependent
    }

    /// Eliminate everything that is not free from the rows and the targets.
    pub(crate) fn second_pass(&self) -> SecondPass {
        Elimination::new(self).run()
    }
}

/// Right-looking elimination: after every pivot all rows are up to date.
struct Elimination<'a> {
    system: &'a ModularSystem,
    rows: Vec<SparseRow>,
    /// Rows that contain an unknown, for the unknowns that are left.
    columns: Vec<Vec<u32>>,
    /// Rows without pivot by length, and unknowns by the length of the column.
    rows_by_length: BTreeSet<(u32, u32)>,
    columns_by_length: BTreeSet<(u32, u32)>,
    pivots: Vec<(u32, u32)>,
    steps: Vec<Vec<(u32, Class)>>,
}

impl<'a> Elimination<'a> {
    fn new(system: &'a ModularSystem) -> Self {
        let rows: Vec<SparseRow> = system
            .rows
            .iter()
            .chain(&system.targets)
            .map(|row| {
                let mut row = row.clone();
                row.sort_unstable_by_key(|entry| entry.0);
                row
            })
            .collect();
        let mut columns = vec![vec![]; system.rank.len()];
        for (i, row) in rows.iter().enumerate() {
            for &(unknown, _) in row {
                columns[unknown as usize].push(i as u32);
            }
        }
        let left = |unknown: &usize| !system.free[*unknown] && !columns[*unknown].is_empty();
        let left: Vec<usize> = (0..columns.len()).filter(left).collect();
        Self {
            rows_by_length: (0..system.rows.len())
                .filter(|&i| !rows[i].is_empty())
                .map(|i| (rows[i].len() as u32, i as u32))
                .collect(),
            columns_by_length: left
                .iter()
                .map(|&unknown| (columns[unknown].len() as u32, unknown as u32))
                .collect(),
            steps: vec![vec![]; rows.len()],
            pivots: vec![],
            system,
            rows,
            columns,
        }
    }

    fn run(mut self) -> SecondPass {
        while let Some((row, unknown)) = self.next_pivot() {
            self.eliminate(row, unknown);
        }
        SecondPass {
            pivots: self.pivots,
            steps: self.steps,
            result: self.rows,
        }
    }

    fn can_be_pivot(&self, row: u32) -> bool {
        (row as usize) < self.system.rows.len()
    }

    /// Estimated work of a pivot: entries that it creates, and a small part of
    /// the products.
    fn cost(&self, row: u32, unknown: u32) -> f64 {
        let pivot = &self.rows[row as usize];
        let column = &self.columns[unknown as usize];
        let products = (pivot.len() - 1) * (column.len() - 1);
        let mut created = 0;
        if products > 0 {
            for &other in column.iter().filter(|&&other| other != row) {
                let mut entries = self.rows[other as usize].iter().map(|e| e.0).peekable();
                for &(unknown, _) in pivot {
                    while entries.next_if(|&other| other < unknown).is_some() {}
                    created += usize::from(entries.peek() != Some(&unknown));
                }
            }
        }
        created as f64 + 0.2 * products as f64
    }

    /// The pivot of the least cost among those of the shortest columns and rows.
    fn next_pivot(&self) -> Option<(u32, u32)> {
        const COLUMNS: usize = 12;
        const ROWS: usize = 6;
        const EACH: usize = 3;
        let mut candidates = vec![];
        for &(_, unknown) in self.columns_by_length.iter().take(COLUMNS) {
            let mut rows: Vec<u32> = self.columns[unknown as usize].clone();
            rows.retain(|&row| self.can_be_pivot(row));
            rows.sort_by_key(|&row| self.rows[row as usize].len());
            candidates.extend(rows.into_iter().take(EACH).map(|row| (row, unknown)));
        }
        for &(_, row) in self.rows_by_length.iter().take(ROWS) {
            let mut unknowns: Vec<u32> = self.rows[row as usize].iter().map(|e| e.0).collect();
            unknowns.retain(|&unknown| !self.system.free[unknown as usize]);
            unknowns.sort_by_key(|&unknown| self.columns[unknown as usize].len());
            candidates.extend(
                unknowns
                    .into_iter()
                    .take(EACH)
                    .map(|unknown| (row, unknown)),
            );
        }
        let mut best = None;
        for (row, unknown) in candidates {
            let cost = self.cost(row, unknown);
            if best.is_none_or(|(least, _)| cost < least) {
                best = Some((cost, (row, unknown)));
            }
        }
        // The shortest columns may all lie in targets only.
        best.map(|(_, pivot)| pivot).or_else(|| {
            self.rows_by_length.iter().find_map(|&(_, row)| {
                let mut unknowns = self.rows[row as usize].iter().map(|entry| entry.0);
                let unknown = unknowns.find(|&unknown| !self.system.free[unknown as usize])?;
                Some((row, unknown))
            })
        })
    }

    fn eliminate(&mut self, pivot_row: u32, unknown: u32) {
        let field = &self.system.field;
        let time = self.pivots.len() as u32;
        let pivot = std::mem::take(&mut self.rows[pivot_row as usize]);
        self.rows_by_length.remove(&(pivot.len() as u32, pivot_row));
        let column = std::mem::take(&mut self.columns[unknown as usize]);
        self.columns_by_length
            .remove(&(column.len() as u32, unknown));
        let place = pivot
            .binary_search_by_key(&unknown, |entry| entry.0)
            .expect("the pivot is an entry of its row");
        let inverse = pivot[place].1.map(|value| field.inv(&value));
        let mut lengths: Vec<(u32, u32)> = vec![];
        for &(other, _) in pivot.iter().filter(|entry| entry.0 != unknown) {
            lengths.push((other, self.columns[other as usize].len() as u32));
            self.columns[other as usize].retain(|&row| row != pivot_row);
        }
        for &row in column.iter().filter(|&&row| row != pivot_row) {
            let old = std::mem::take(&mut self.rows[row as usize]);
            let at = old
                .binary_search_by_key(&unknown, |entry| entry.0)
                .expect("the column lists the rows of the unknown");
            let factor: Residues = std::array::from_fn(|q| field.mul(old[at].1[q], inverse[q]));
            let mut new = Vec::with_capacity(old.len() + pivot.len());
            let mut left = old.iter().peekable();
            for &(other, value) in &pivot {
                while let Some(&entry) = left.next_if(|entry| entry.0 < other) {
                    new.push(entry);
                }
                let here = left.next_if(|entry| entry.0 == other);
                if other == unknown {
                    continue;
                }
                let start = here.map_or([field.zero(); 4], |entry| entry.1);
                let sum: Residues = std::array::from_fn(|q| {
                    let mut sum = start[q];
                    field.sub_mul_assign(&mut sum, factor[q], value[q]);
                    sum
                });
                let vanishes = sum.iter().all(|value| field.is_zero(value));
                match (here.is_some(), vanishes) {
                    (false, false) => self.columns[other as usize].push(row),
                    (true, true) => self.columns[other as usize].retain(|&other| other != row),
                    _ => {}
                }
                if !vanishes {
                    new.push((other, sum));
                }
            }
            new.extend(left);
            if self.can_be_pivot(row) {
                self.rows_by_length.remove(&(old.len() as u32, row));
                if !new.is_empty() {
                    self.rows_by_length.insert((new.len() as u32, row));
                }
            }
            self.rows[row as usize] = new;
            self.steps[row as usize].push((time, Class::of(&factor)));
        }
        for (other, length) in lengths {
            if !self.system.free[other as usize] {
                self.columns_by_length.remove(&(length, other));
                let length = self.columns[other as usize].len() as u32;
                if length > 0 {
                    self.columns_by_length.insert((length, other));
                }
            }
        }
        self.rows[pivot_row as usize] = pivot;
        self.pivots.push((pivot_row, unknown));
    }
}

/// A program and what belongs to its numbers.
pub(crate) struct Recorded {
    pub program: Program,
    /// Unknown by column, the left out ones included.
    pub unknowns: Vec<u32>,
    /// Products by the class of the product, in the order of [`Class`].
    pub products: [usize; 4],
    /// Open unknowns, increasing.
    pub open: Vec<u32>,
}

impl SecondPass {
    /// Keep what the targets need, and what words of the unknowns `words` need.
    /// The unknowns without a pivot that these bring in become open columns.
    /// `terms(row)` lists the entries of a row or, after the rows, of a target by
    /// unknown and coefficient; `fixed` tells whether a coefficient is the same
    /// at every point.
    pub(crate) fn program(
        &self,
        system: &ModularSystem,
        words: &[u32],
        terms: impl Fn(usize) -> Vec<(u32, u32)>,
        fixed: impl Fn(u32) -> bool,
    ) -> Result<Recorded> {
        let rows = system.rows.len();
        let mut pivot_of = vec![NONE; system.rank.len()];
        for (time, &(_, unknown)) in self.pivots.iter().enumerate() {
            pivot_of[unknown as usize] = time as u32;
        }
        // A target lists all its steps. A word also needs the steps that the
        // entries of its pivot rows bring in.
        let mut open: Vec<(u32, bool)> = self.steps[rows..]
            .iter()
            .flatten()
            .map(|&(step, _)| (step, false))
            .collect();
        let mut left_open = BTreeSet::new();
        let mut need = |unknown: u32, open: &mut Vec<(u32, bool)>| {
            if system.free[unknown as usize] {
                return;
            }
            match pivot_of[unknown as usize] {
                NONE => {
                    left_open.insert(unknown);
                }
                pivot => open.push((pivot, true)),
            }
        };
        for &unknown in words {
            need(unknown, &mut open);
        }
        let mut keep = vec![(false, false); self.pivots.len()];
        while let Some((pivot, word)) = open.pop() {
            let seen = &mut keep[pivot as usize];
            if seen.0 && (seen.1 || !word) {
                continue;
            }
            *seen = (true, seen.1 || word);
            let row = self.pivots[pivot as usize].0 as usize;
            open.extend(self.steps[row].iter().map(|&(step, _)| (step, false)));
            if word {
                for &(unknown, _) in &self.result[row] {
                    if pivot_of[unknown as usize] != pivot {
                        need(unknown, &mut open);
                    }
                }
            }
        }

        let mut number = vec![NONE; self.pivots.len()];
        let mut column = vec![NONE; system.rank.len()];
        let (mut kept, mut unknowns) = (vec![], vec![]);
        for (time, &(row, unknown)) in self.pivots.iter().enumerate() {
            if keep[time].0 {
                number[time] = kept.len() as u32;
                column[unknown as usize] = kept.len() as u32;
                kept.push(row);
                unknowns.push(unknown);
            }
        }
        for &unknown in system.free_list.iter().chain(&left_open) {
            column[unknown as usize] = unknowns.len() as u32;
            unknowns.push(unknown);
        }
        let known = unknowns.len() as u32;
        let mut program = Program {
            pivots: kept.len(),
            free: system.free_list.len(),
            open: left_open.len(),
            ..Program::default()
        };
        let mut products = [0; 4];
        // Class of every item of `program.entries`.
        let mut classes: Vec<Class> = vec![];
        let targets = rows..self.steps.len();
        for row in kept.iter().map(|&row| row as usize).chain(targets) {
            let own = program.terms.len();
            let (mut used, mut others) = (vec![], vec![]);
            for (unknown, coefficient) in terms(row) {
                let column = &mut column[unknown as usize];
                if *column == NONE {
                    // No pivot that is needed: the unknown cancels wherever the
                    // row is used.
                    *column = unknowns.len() as u32;
                    unknowns.push(unknown);
                }
                let list = if *column < known {
                    &mut used
                } else {
                    &mut others
                };
                list.push((*column, coefficient));
            }
            let steps = self.steps[row]
                .iter()
                .map(|&(time, class)| (number[time as usize], class));
            for (step, factor) in steps.clone() {
                for item in program.entries.range(step as usize) {
                    products[factor.with(classes[item]) as usize] += 1;
                }
            }
            if row < rows {
                let early = used.iter().chain(&others).all(|term| fixed(term.1))
                    && steps.clone().all(|step| program.fixed[step.0 as usize]);
                program.fixed.push(early);
            }
            program.terms.push(used);
            program.others.push(others);
            program.steps.push(steps.map(|step| step.0));
            let mut entries = vec![];
            for (unknown, values) in &self.result[row] {
                if row >= rows && !system.free[*unknown as usize] {
                    return Err(Error::Reduction(format!(
                        "no row reduces unknown {unknown} to the free ones"
                    )));
                }
                let column = column[*unknown as usize];
                if column < known && (column as usize != own || own >= kept.len()) {
                    entries.push((column, Class::of(values)));
                }
            }
            if row < rows {
                program
                    .complete
                    .push(entries.len() + 1 == self.result[row].len());
            }
            entries.sort_unstable();
            classes.extend(entries.iter().map(|entry| entry.1));
            program
                .entries
                .push(entries.into_iter().map(|entry| entry.0));
        }
        program.left_out = unknowns.len() as u32 - known;
        Ok(Recorded {
            program,
            unknowns,
            products,
            open: left_open.into_iter().collect(),
        })
    }
}
