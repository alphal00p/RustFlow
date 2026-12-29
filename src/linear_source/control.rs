//! Exact control of a program modulo a prime.
//!
//! The replay forms every target as `target - sum_i c_i row_i`, where `row_i` are
//! the equations themselves. For a random combination of the targets the factors
//! `c_i` follow from the factors of the steps by one pass backwards. The control
//! adds up the equations with these factors, *with all their unknowns*, also
//! those that the program leaves out, and compares with the entries that the
//! program states. It sees an entry that is missing in a target, an unknown that
//! was left out although it does not cancel, and a wrong mark or step.
//!
//! An error stays unseen if its contribution vanishes modulo the prime at the
//! random numbers of the control. For a contribution of total degree `d` in all
//! variables that has probability at most `d / 2^62`.
use super::program::{Engine, Program};
use super::record::Residue;
use symbolica::domains::{Ring, RingOps, finite_field::Zp64};

/// Residues of one replay.
pub(crate) struct ModularEngine<'a> {
    field: &'a Zp64,
    numbers: &'a [Residue],
    work: Vec<Residue>,
    /// Every row: the inverse of the pivot, then the entries.
    store: Vec<Residue>,
    /// Factors of the steps of the row in work.
    factors: Vec<Residue>,
    row_factors: Vec<Vec<Residue>>,
    targets: Vec<Vec<Residue>>,
    zero_pivot: Option<usize>,
}

impl Engine for ModularEngine<'_> {
    const EXTRA: usize = 1;

    fn begin(&mut self, slots: usize, terms: &[(u32, u32)], place: &[u32]) {
        self.work.clear();
        self.work.resize(slots, self.field.zero());
        for &(column, number) in terms {
            let entry = &mut self.work[place[column as usize] as usize];
            *entry = self.field.add(*entry, self.numbers[number as usize]);
        }
    }

    fn step(&mut self, slot: usize, at: usize, columns: &[u32], _: usize, place: &[u32]) {
        let factor = self.field.mul(self.work[slot], self.store[at]);
        self.factors.push(factor);
        for (value, &column) in self.store[at + 1..].iter().zip(columns) {
            let entry = &mut self.work[place[column as usize] as usize];
            self.field.sub_mul_assign(entry, factor, *value);
        }
    }

    fn keep(&mut self, row: usize, at: usize, count: usize) {
        let inverse = self.field.try_inv(&self.work[1]);
        if inverse.is_none() {
            self.zero_pivot = self.zero_pivot.or(Some(row));
        }
        self.store[at] = inverse.unwrap_or(self.field.zero());
        self.store[at + 1..at + 1 + count].copy_from_slice(&self.work[2..count + 2]);
        self.row_factors[row] = std::mem::take(&mut self.factors);
    }

    fn target(&mut self, target: usize, count: usize) {
        self.targets[target] = self.work[2..count + 2].to_vec();
        let row = self.row_factors.len() - self.targets.len() + target;
        self.row_factors[row] = std::mem::take(&mut self.factors);
    }
}

/// Entries of the targets, and the factors of the steps of every row.
pub(crate) struct ModularReplay {
    pub targets: Vec<Vec<Residue>>,
    /// The first pivot that is zero. The entries mean nothing then.
    pub zero_pivot: Option<usize>,
    factors: Vec<Vec<Residue>>,
}

impl ModularReplay {
    /// Replay `program` with one residue for every coefficient; `early` are the
    /// residues for the rows that are formed once per line.
    pub(crate) fn new(
        field: &Zp64,
        program: &Program,
        numbers: &[Residue],
        early: &[Residue],
    ) -> Self {
        let layout = program.layout(ModularEngine::EXTRA);
        let mut engine = ModularEngine {
            field,
            numbers: early,
            work: vec![],
            store: vec![field.zero(); layout.size],
            factors: vec![],
            row_factors: vec![vec![]; program.terms.len()],
            targets: vec![vec![]; program.targets()],
            zero_pivot: None,
        };
        let mut place = vec![];
        program.run(&layout, true, &mut engine, &mut place);
        engine.numbers = numbers;
        program.run(&layout, false, &mut engine, &mut place);
        Self {
            targets: engine.targets,
            zero_pivot: engine.zero_pivot,
            factors: engine.row_factors,
        }
    }

    /// Which entries of the targets are zero, for all targets in one list.
    pub(crate) fn vanishing(&self, field: &Zp64) -> Vec<bool> {
        let entries = self.targets.iter().flatten();
        entries.map(|value| field.is_zero(value)).collect()
    }

    /// Whether the program states every entry of the targets. `random` gives one
    /// independent residue for every target.
    pub(crate) fn is_complete(
        &self,
        field: &Zp64,
        program: &Program,
        numbers: &[Residue],
        random: impl Fn(usize) -> Residue,
    ) -> bool {
        let rows = program.terms.len();
        let columns = program.known() + program.left_out as usize;
        let mut weights = vec![field.zero(); rows];
        let mut sums = vec![field.zero(); columns];
        for row in (0..rows).rev() {
            if row >= program.pivots {
                weights[row] = random(row - program.pivots);
                let target = row - program.pivots;
                for (&column, value) in program.entries.get(row).iter().zip(&self.targets[target]) {
                    field.sub_mul_assign(&mut sums[column as usize], weights[row], *value);
                }
            }
            let weight = weights[row];
            if field.is_zero(&weight) {
                continue;
            }
            for (&step, factor) in program.steps.get(row).iter().zip(&self.factors[row]) {
                field.sub_mul_assign(&mut weights[step as usize], weight, *factor);
            }
            for &(column, number) in program.terms.get(row).iter().chain(program.others.get(row)) {
                field.add_mul_assign(&mut sums[column as usize], weight, numbers[number as usize]);
            }
        }
        sums.iter().all(|sum| field.is_zero(sum))
    }
}
