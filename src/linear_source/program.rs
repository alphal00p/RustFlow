//! The recorded elimination and the one loop that replays it.
use serde::{Deserialize, Serialize};

/// A list of lists, stored one after the other.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct Lists<T> {
    ends: Vec<u32>,
    items: Vec<T>,
}

impl<T> Lists<T> {
    pub(crate) fn push(&mut self, list: impl IntoIterator<Item = T>) {
        self.items.extend(list);
        self.ends
            .push(u32::try_from(self.items.len()).expect("fewer than 2^32 recorded items"));
    }

    pub(crate) fn len(&self) -> usize {
        self.ends.len()
    }

    /// Place of a list among all items.
    pub(crate) fn range(&self, list: usize) -> std::ops::Range<usize> {
        let start = if list == 0 { 0 } else { self.ends[list - 1] };
        start as usize..self.ends[list] as usize
    }

    pub(crate) fn get(&self, list: usize) -> &[T] {
        &self.items[self.range(list)]
    }

    /// Whether the ends increase and close the items, as after reading a file.
    pub(crate) fn consistent(&self) -> bool {
        self.ends.is_sorted() && self.ends.last().map_or(0, |&end| end as usize) == self.items.len()
    }
}

/// The operations of one elimination without its numbers.
///
/// Columns are numbered by elimination: column `i` is the pivot of row `i`, and
/// the free unknowns follow after the last pivot, then the open ones. A row contains only columns
/// that are eliminated later than its own, so the rows that a row needs are
/// subtracted in increasing order. After the pivot rows come the target rows,
/// which are reduced to the free unknowns and have no pivot.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct Program {
    /// Number of pivot rows.
    pub pivots: usize,
    /// Number of free unknowns.
    pub free: usize,
    /// Number of open unknowns: not free, and no row removes them. They occur in
    /// rows that only words need, and a word is good if they cancel in it.
    pub open: usize,
    /// Start of every row: column and number of the coefficient.
    pub terms: Lists<(u32, u32)>,
    /// Pivot rows that are subtracted from every row, increasing.
    pub steps: Lists<u32>,
    /// Columns that stay in every row, without the pivot.
    pub entries: Lists<u32>,
    /// Terms of every row whose unknowns the record found to cancel wherever the
    /// row is used. They are numbered after the open unknowns, take no part in
    /// the replay and serve the control only.
    pub others: Lists<(u32, u32)>,
    /// Number of these unknowns.
    pub left_out: u32,
    /// Pivot rows whose entries are all kept; the others are good for the targets
    /// of the record only.
    pub complete: Vec<bool>,
    /// Pivot rows that do not depend on the point: neither do their terms nor
    /// the rows that they need. They are formed once for a line.
    pub fixed: Vec<bool>,
}

/// A target row for [`Program::with_targets`]: its start, the pivot rows that are
/// subtracted from it and the columns that stay, both increasing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Target {
    pub terms: Vec<(u32, u32)>,
    pub steps: Vec<u32>,
    pub entries: Vec<u32>,
}

/// Where the numbers of a replay lie and in which order the rows are formed.
///
/// A row is formed directly before the first row that needs it, and its storage
/// is given to later rows after its last use. Both keep the rows in the caches.
/// The fixed rows lie at the start and stay.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct Layout {
    /// The fixed rows that the targets need, in the order of the work.
    pub fixed: Vec<u32>,
    /// The other rows and the targets.
    pub schedule: Vec<u32>,
    /// Place of every pivot row in the store.
    pub at: Vec<u32>,
    /// Items of the store.
    pub size: usize,
}

/// The free intervals of a store, by start and by size, so that the first one that is
/// long enough is found without a look at all.
struct Free {
    rooms: std::collections::BTreeMap<usize, usize>,
    /// The starts of all intervals with `2^k <= room < 2^(k + 1)`.
    classes: [std::collections::BTreeSet<usize>; usize::BITS as usize],
}

impl Default for Free {
    fn default() -> Self {
        Self {
            rooms: Default::default(),
            classes: std::array::from_fn(|_| Default::default()),
        }
    }
}

impl Free {
    fn insert(&mut self, start: usize, room: usize) {
        self.rooms.insert(start, room);
        self.classes[room.ilog2() as usize].insert(start);
    }

    fn remove(&mut self, start: usize) -> Option<usize> {
        let room = self.rooms.remove(&start)?;
        self.classes[room.ilog2() as usize].remove(&start);
        Some(room)
    }

    /// The first interval with this room, removed.
    fn take(&mut self, length: usize) -> Option<(usize, usize)> {
        let class = length.ilog2() as usize;
        // All longer ones in the classes above, and some in the own one.
        let above = self.classes[class + 1..].iter().filter_map(|c| c.first());
        let above = above.min().copied().unwrap_or(usize::MAX);
        let own = self.classes[class].range(..above);
        let start = own.copied().find(|start| self.rooms[start] >= length);
        let start = start.unwrap_or(above);
        Some((start, self.remove(start)?))
    }
}

/// Numbers that a program can be replayed with. Slot 0 of the working row takes
/// what goes to columns that the record found to vanish, slot 1 is the pivot.
pub(crate) trait Engine {
    /// Items of the store that a pivot row needs beside its entries.
    const EXTRA: usize;
    /// Start a working row of `slots` slots with its first terms.
    fn begin(&mut self, slots: usize, terms: &[(u32, u32)], place: &[u32]);
    /// Remove the entry in `slot` with the pivot row at `at` in the store, whose
    /// entries have the given columns; the row at `next` follows.
    fn step(&mut self, slot: usize, at: usize, columns: &[u32], next: usize, place: &[u32]);
    /// Keep the working row as pivot row `row` at `at` in the store: slot 1 and
    /// the `count` slots after it.
    fn keep(&mut self, row: usize, at: usize, count: usize);
    /// Hand out the working row of a target: `count` slots from slot 2.
    fn target(&mut self, target: usize, count: usize);
}

impl Program {
    /// Number of columns that take part in the replay.
    pub(crate) fn known(&self) -> usize {
        self.pivots + self.free + self.open
    }

    /// Number of target rows.
    pub(crate) fn targets(&self) -> usize {
        self.terms.len() - self.pivots
    }

    /// How the pivot rows reduce a new target that starts with `terms`. The error
    /// is a column whose row the record keeps for its own targets only.
    pub(crate) fn reduction(&self, terms: Vec<(u32, u32)>) -> Result<Target, u32> {
        let mut open: std::collections::BTreeSet<u32> = terms.iter().map(|t| t.0).collect();
        let (mut steps, mut entries) = (vec![], vec![]);
        // A pivot row brings in only columns that are removed later.
        while let Some(column) = open.pop_first() {
            let row = column as usize;
            if row >= self.pivots {
                entries.push(column);
            } else if self.complete[row] {
                steps.push(column);
                open.extend(self.entries.get(row));
            } else {
                return Err(column);
            }
        }
        Ok(Target {
            terms,
            steps,
            entries,
        })
    }

    /// The same pivot rows with other targets.
    pub(crate) fn with_targets(&self, targets: &[Target]) -> Self {
        let mut out = Self {
            pivots: self.pivots,
            free: self.free,
            open: self.open,
            left_out: self.left_out,
            fixed: self.fixed.clone(),
            complete: self.complete.clone(),
            ..Self::default()
        };
        for row in 0..self.pivots {
            out.terms.push(self.terms.get(row).iter().copied());
            out.steps.push(self.steps.get(row).iter().copied());
            out.entries.push(self.entries.get(row).iter().copied());
            out.others.push(self.others.get(row).iter().copied());
        }
        for target in targets {
            out.terms.push(target.terms.iter().copied());
            out.steps.push(target.steps.iter().copied());
            out.entries.push(target.entries.iter().copied());
            out.others.push([]);
        }
        out
    }

    /// Order of the work and places in the store, with `extra` items per row.
    pub(crate) fn layout(&self, extra: usize) -> Layout {
        let rows = self.terms.len();
        let (mut early, mut schedule) = (vec![], vec![]);
        let mut seen = vec![false; rows];
        for target in self.pivots..rows {
            let mut open = vec![(target, 0)];
            while let Some((row, done)) = open.pop() {
                match self.steps.get(row).get(done) {
                    None if row < self.pivots && self.fixed[row] => early.push(row as u32),
                    None => schedule.push(row as u32),
                    Some(&step) => {
                        open.push((row, done + 1));
                        if !std::mem::replace(&mut seen[step as usize], true) {
                            open.push((step as usize, 0));
                        }
                    }
                }
            }
        }
        let length = |row: usize| self.entries.get(row).len() + extra;
        let place = |start: usize| u32::try_from(start).expect("fewer than 2^32 stored numbers");
        let (mut at, mut size) = (vec![0; self.pivots], 0);
        for &row in &early {
            at[row as usize] = place(size);
            size += length(row as usize);
        }
        let mut last = vec![0; self.pivots];
        for (time, &row) in schedule.iter().enumerate() {
            for &step in self.steps.get(row as usize) {
                last[step as usize] = time;
            }
        }
        // First free interval that is long enough, from the start of the store.
        let mut free = Free::default();
        free.insert(size, usize::MAX);
        for (time, &row) in schedule.iter().enumerate() {
            let row = row as usize;
            if row < self.pivots {
                let (start, room) = free
                    .take(length(row))
                    .expect("the last interval has no end");
                let end = start + length(row);
                if room > length(row) {
                    free.insert(
                        end,
                        if room == usize::MAX {
                            room
                        } else {
                            room - length(row)
                        },
                    );
                }
                at[row] = place(start);
                size = size.max(end);
            }
            for &step in self.steps.get(row) {
                let step = step as usize;
                if last[step] != time || self.fixed[step] {
                    continue;
                }
                let (mut start, mut room) = (at[step] as usize, length(step));
                if let Some(next) = free.remove(start + room) {
                    room = next.saturating_add(room);
                }
                let before = free.rooms.range(..start).next_back();
                if let Some((before, length)) = before.map(|(&at, &length)| (at, length))
                    && before + length == start
                {
                    free.remove(before);
                    start = before;
                    room = room.saturating_add(length);
                }
                free.insert(start, room);
            }
        }
        Layout {
            fixed: early,
            schedule,
            at,
            size,
        }
    }

    /// Replay the fixed rows, or the others with the targets. `place` is work
    /// space that is zero before and after.
    #[inline(always)]
    pub(crate) fn run(
        &self,
        layout: &Layout,
        fixed: bool,
        engine: &mut impl Engine,
        place: &mut Vec<u32>,
    ) {
        place.resize(self.known(), 0);
        for &row in [&layout.schedule, &layout.fixed][usize::from(fixed)] {
            self.run_row(row as usize, layout, engine, place);
        }
    }

    #[inline(always)]
    fn run_row(&self, row: usize, layout: &Layout, engine: &mut impl Engine, place: &mut [u32]) {
        let (terms, steps) = (self.terms.get(row), self.steps.get(row));
        let entries = self.entries.get(row);
        let mut slots = 2;
        for &column in entries.iter().chain(steps) {
            place[column as usize] = slots;
            slots += 1;
        }
        if row < self.pivots {
            place[row] = 1;
        }
        engine.begin(slots as usize, terms, place);
        for (k, &step) in steps.iter().enumerate() {
            let next = steps.get(k + 1).unwrap_or(&step);
            engine.step(
                place[step as usize] as usize,
                layout.at[step as usize] as usize,
                self.entries.get(step as usize),
                layout.at[*next as usize] as usize,
                place,
            );
        }
        if row < self.pivots {
            engine.keep(row, layout.at[row] as usize, entries.len());
            place[row] = 0;
        } else {
            engine.target(row - self.pivots, entries.len());
        }
        for &column in entries.iter().chain(steps) {
            place[column as usize] = 0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::Free;

    #[test]
    fn the_first_interval_that_is_long_enough_is_taken() {
        // Expected: the same as from a look at all intervals in order.
        let random = |k: u64| crate::linear_source::mix(k.wrapping_mul(0x9e37_79b9_7f4a_7c15));
        let mut free = Free::default();
        free.insert(1 << 30, usize::MAX);
        let mut at = 0;
        for k in 0..3000 {
            let room = 1 + (random(k) % 97) as usize;
            free.insert(at, room);
            at += room + 1 + (random(k + 5000) % 3) as usize;
        }
        for k in 0..4000 {
            let length = 1 + (random(k + 10_000) % 120) as usize;
            let mut all = free.rooms.iter().map(|(&start, &room)| (start, room));
            let expected = all.find(|&(_, room)| room >= length);
            assert_eq!(free.take(length), expected);
            let (start, room) = expected.unwrap();
            if room > length {
                let rest = if room == usize::MAX {
                    room
                } else {
                    room - length
                };
                free.insert(start + length, rest);
            }
        }
        for class in 0..free.classes.len() {
            let right = |start: &usize| free.rooms[start].ilog2() as usize == class;
            assert!(free.classes[class].iter().all(right));
        }
    }
}
