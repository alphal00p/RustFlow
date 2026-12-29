//! Nonzero entries of the matrix and its coupled blocks.
use crate::{Error, Result};

/// The entries of a matrix that can differ from zero, and its coupled blocks:
/// the strongly connected components of the dependencies, every block after
/// those it needs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BlockPattern {
    dimension: usize,
    entries: Vec<(u32, u32)>,
    blocks: Vec<Vec<u32>>,
}

impl BlockPattern {
    /// The pattern of a square matrix from its entries `(row, column)`, counted
    /// from zero. Samples refer to entries by their position in this list.
    pub fn new(dimension: usize, entries: Vec<(u32, u32)>) -> Result<Self> {
        let mut columns = vec![Vec::new(); dimension];
        for &(row, column) in &entries {
            if row as usize >= dimension || column as usize >= dimension {
                return Err(Error::InvalidInput(format!(
                    "entry ({row}, {column}) outside dimension {dimension}"
                )));
            }
            columns[row as usize].push(column);
        }
        for (row, columns) in columns.iter_mut().enumerate() {
            columns.sort_unstable();
            if let Some(pair) = columns.windows(2).find(|pair| pair[0] == pair[1]) {
                return Err(Error::InvalidInput(format!(
                    "entry ({row}, {}) is given twice",
                    pair[0]
                )));
            }
        }
        Ok(Self {
            dimension,
            blocks: components(&columns),
            entries,
        })
    }

    /// Number of rows.
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// The entries `(row, column)`.
    pub fn entries(&self) -> &[(u32, u32)] {
        &self.entries
    }

    /// The coupled blocks, in the order in which they are solved.
    pub fn blocks(&self) -> &[Vec<u32>] {
        &self.blocks
    }
}

/// Tarjan's algorithm without recursion. A component is complete when all that
/// it depends on are, which is the order of the solution.
fn components(columns: &[Vec<u32>]) -> Vec<Vec<u32>> {
    const NEW: u32 = u32::MAX;
    let n = columns.len();
    let (mut index, mut low) = (vec![NEW; n], vec![0; n]);
    let mut waiting = vec![false; n];
    let (mut stack, mut blocks) = (Vec::new(), Vec::new());
    let mut count = 0;
    for root in 0..n {
        if index[root] != NEW {
            continue;
        }
        let mut path = vec![(root, 0)];
        while let Some(&mut (v, ref mut next)) = path.last_mut() {
            if *next == 0 {
                index[v] = count;
                low[v] = count;
                count += 1;
                stack.push(v as u32);
                waiting[v] = true;
            }
            if let Some(&w) = columns[v].get(*next) {
                *next += 1;
                let w = w as usize;
                if index[w] == NEW {
                    path.push((w, 0));
                } else if waiting[w] {
                    low[v] = low[v].min(index[w]);
                }
                continue;
            }
            path.pop();
            if let Some(&(parent, _)) = path.last() {
                low[parent] = low[parent].min(low[v]);
            }
            if low[v] == index[v] {
                let start = stack
                    .iter()
                    .rposition(|&w| w as usize == v)
                    .expect("a component contains its root");
                let mut block = stack.split_off(start);
                for &w in &block {
                    waiting[w as usize] = false;
                }
                block.sort_unstable();
                blocks.push(block);
            }
        }
    }
    blocks
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn blocks_are_the_coupled_components_in_order_of_dependence() {
        // 0 <- 3, {1, 2, 4} coupled and dependent on 0, 5 alone.
        let entries = vec![(0, 3), (1, 2), (2, 4), (4, 1), (2, 0), (4, 4), (5, 1)];
        let pattern = BlockPattern::new(6, entries).unwrap();
        assert_eq!(pattern.blocks(), [vec![3], vec![0], vec![1, 2, 4], vec![5]]);
        assert!(BlockPattern::new(2, vec![(0, 1), (0, 1)]).is_err());
        assert!(BlockPattern::new(2, vec![(0, 2)]).is_err());
    }
}
