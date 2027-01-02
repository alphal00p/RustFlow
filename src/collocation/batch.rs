//! A coupled block solved in eight lanes at once.
//!
//! The lanes differ in the values of the samples only, so their equations are
//! factorised together with the same exchanges of rows. The corrections are integers
//! of 51 bits in units of their function, and solution and residual are long numbers in
//! fixed point: every product is exact, and a correction is added to the solution and
//! taken from the residual as the same number. The factors decide how fast this
//! converges and not what it converges to.
//!
//! Real equations only. [`Batch::solve`] gives `None` for everything it does not do, and
//! for every doubt; then the lanes are solved one after the other by [`super::solver`].
use super::SampleValues;
use super::arithmetic::Words;
use super::grid::Grid;
use super::solver::{Block, LEAST_GAIN, MAX_CORRECTIONS, Vector};
use crate::wide::{Way, by_way};

/// Lanes of one vector.
pub(super) const LANES: usize = 8;
const LIMB: usize = 52;
const MASK: u64 = (1 << LIMB) - 1;
/// Bits of a correction below the largest one of its function.
const SHORT: i32 = 50;
/// Bits that sums of products need above their largest term.
const ROOM: i32 = 12;
/// Exponent that stands for zero.
const NOTHING: i32 = -100_000;
/// Columns that a factorisation finishes before it changes those to their right.
const PANEL: usize = 32;
/// Terms of one sum, for which the accumulators have the room.
const MOST_TERMS: usize = 500;
/// Largest number of equations here: 1 GiB of factors.
const MOST_UNKNOWNS: usize = 4096;

/// One number in every lane.
#[repr(C, align(64))]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Eight(pub(super) [f64; LANES]);

#[repr(C, align(64))]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Whole([u64; LANES]);

/// The instructions to solve with.
#[derive(Clone, Copy, Debug)]
pub(super) struct Batch(pub(super) Way);

/// Equations of one block in eight lanes.
pub(super) struct Equations<'a> {
    pub(super) block: &'a Block,
    pub(super) grid: &'a Grid,
    pub(super) samples: &'a [&'a SampleValues],
    /// The lanes of the samples that are solved here, and their number there.
    pub(super) lane: [usize; LANES],
    pub(super) lanes: usize,
    pub(super) bits: u32,
}

/// Factors with row exchanges, the same for all lanes.
pub(super) struct Factors {
    size: usize,
    matrix: Vec<Eight>,
    /// One over the diagonal.
    inverse: Vec<Eight>,
    /// Row `i` of the factors is row `order[i]` of the equations.
    order: Vec<usize>,
    /// Row `i` of the equations was multiplied by `2^-scales[i]`.
    pub(super) scales: Vec<i32>,
    /// The factors with twice the digits, instead of `matrix` and `inverse`.
    double: Option<Double>,
}

/// A number in every lane as the sum of two.
type Pair = [Eight; 2];

struct Double {
    matrix: Vec<Pair>,
    inverse: Vec<Pair>,
}

/// The solution of a block, `[(node - 1) * functions + function]` by lane.
pub(super) struct Solved {
    pub(super) factors: Factors,
    pub(super) values: Vec<Vector>,
    pub(super) corrections: usize,
}

/// The matrix of the derivative in fixed point, for all blocks of a cell.
pub(super) struct Derivative {
    limbs: usize,
    nodes: usize,
    /// Of `D_ij + 2^(top bit)`, `[(i * nodes + j) * limbs + limb]`.
    numbers: Vec<u64>,
    /// Exponent of the largest entry of every row, without the start.
    tops: Vec<i32>,
    /// Sums over `j >= 1` of the numbers, times half a unit of the corrections.
    sums: Vec<u64>,
}

macro_rules! by_limbs {
    ($limbs:expr, $self:ident . $f:ident ( $($argument:expr),* $(,)? )) => {
        match $limbs {
            3 => $self.$f::<3, 4>($($argument),*),
            4 => $self.$f::<4, 5>($($argument),*),
            5 => $self.$f::<5, 6>($($argument),*),
            6 => $self.$f::<6, 7>($($argument),*),
            7 => $self.$f::<7, 8>($($argument),*),
            _ => None,
        }
    };
}

/// Limbs with which sums are good to more than the working bits, or 0.
fn limbs_for(bits: u32) -> usize {
    let limbs = (bits as usize + 46).div_ceil(LIMB).max(3);
    if limbs <= 7 { limbs } else { 0 }
}

/// 64 bits of a number from bit `at` on.
#[inline(always)]
fn bits_at(mantissa: &[u64], at: i64) -> u64 {
    let (word, shift) = (at.div_euclid(64), at.rem_euclid(64) as u32);
    let part = |word: i64| {
        let word = usize::try_from(word).ok();
        word.and_then(|word| mantissa.get(word)).map_or(0, |&w| w)
    };
    (part(word) >> shift) | ((part(word + 1) << 1) << (63 - shift))
}

/// `value * 2^place` cut to an integer, as limbs of a number in two's complement.
#[inline(always)]
fn fixed(words: &Words, index: usize, place: i32, mut out: impl FnMut(usize, u64), limbs: usize) {
    if words.is_zero(index) {
        return (0..limbs).for_each(|limb| out(limb, 0));
    }
    let mantissa = words.mantissa(index);
    let low = 64 * mantissa.len() as i64 - i64::from(words.exponent(index)) - i64::from(place);
    let negative = words.is_negative(index);
    let mut carry = u64::from(negative);
    for limb in 0..limbs {
        let mut part = bits_at(mantissa, low + (LIMB * limb) as i64) & MASK;
        if negative {
            part = (part ^ MASK) + carry;
            carry = part >> LIMB;
            part &= MASK;
        }
        out(limb, part);
    }
}

/// Store the number of `limbs` limbs in two's complement, the highest one with its
/// sign, times `2^-place`.
fn store(limbs: &[u64], place: i32, target: &mut Words, index: usize) {
    let negative = (limbs[limbs.len() - 1] as i64) < 0;
    let mut words = [0_u64; 9];
    let mut carry = u64::from(negative);
    for (limb, &part) in limbs.iter().enumerate() {
        let mut part = part & MASK;
        if negative {
            part = (part ^ MASK) + carry;
            carry = part >> LIMB;
            part &= MASK;
        }
        let (word, shift) = (limb * LIMB / 64, limb * LIMB % 64);
        words[word] |= part << shift;
        words[word + 1] |= (part >> 1) >> (63 - shift);
    }
    let Some(last) = words.iter().rposition(|&word| word != 0) else {
        return target.clear(index);
    };
    let length = 64 * (last as i64 + 1) - i64::from(words[last].leading_zeros());
    target.put(index, negative, length as i32 - place, |from_top| {
        bits_at(&words, length - 64 * (from_top as i64 + 1))
    });
}

impl Batch {
    /// `None` if the sums would not be good enough.
    pub(super) fn derivative(self, grid: &Grid, bits: u32) -> Option<Derivative> {
        let (limbs, n) = (limbs_for(bits), grid.len());
        if limbs == 0 || n > MOST_TERMS {
            return None;
        }
        let mut result = Derivative {
            limbs,
            nodes: n,
            numbers: vec![0; n * n * limbs],
            tops: vec![NOTHING; n],
            sums: vec![0; n * (limbs + 1)],
        };
        for i in 1..n {
            let top = (1..n).map(|j| grid.derivative.exponent(i * n + j)).max()?;
            let top = top.max(NOTHING);
            result.tops[i] = top;
            let place = (LIMB * limbs) as i32 - ROOM - top;
            let mut sums = vec![0; limbs];
            for j in 1..n {
                let numbers = &mut result.numbers[(i * n + j) * limbs..][..limbs];
                let out = |limb: usize, part| numbers[limb] = part;
                fixed(&grid.derivative, i * n + j, place, out, limbs);
                numbers[limbs - 1] ^= 1 << (LIMB - 1);
                sums.iter_mut().zip(numbers).for_each(|(s, x)| *s += *x);
            }
            let row = &mut result.sums[i * (limbs + 1)..][..limbs + 1];
            for (limb, sum) in sums.into_iter().enumerate() {
                row[limb] += (sum & 1) << (LIMB - 1);
                row[limb + 1] += sum >> 1;
            }
        }
        Some(result)
    }

    /// Solve a block for the right-hand sides, one per lane.
    pub(super) fn solve(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        right: &[Vector],
    ) -> Option<Solved> {
        let block = equations.block;
        let real = equations.samples.iter().all(|sample| {
            sample.imaginary.as_ref().is_none_or(|words| {
                block.inside.iter().all(|&(_, _, entry)| {
                    let mut lanes = equations.lane.iter();
                    lanes.all(|lane| words.is_zero(entry * equations.lanes + lane))
                })
            })
        });
        let size = (derivative.nodes - 1) * block.components.len();
        if !real || size > MOST_UNKNOWNS || block.components.len() > MOST_TERMS {
            return None;
        }
        let factors = by_way!(self.0, factorise(equations))?;
        by_limbs!(
            derivative.limbs,
            self.correct(equations, derivative, right, factors)
        )
    }

    /// The factors for [`Self::solve_with`], under the conditions of [`Self::solve`], on demand
    /// with twice the digits of a number of 64 bits.
    pub(super) fn factors(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        double: bool,
    ) -> Option<Factors> {
        let size = (derivative.nodes - 1) * equations.block.components.len();
        let real = equations.samples.iter().all(|s| s.imaginary.is_none());
        if !real || size > MOST_UNKNOWNS || equations.block.components.len() > MOST_TERMS {
            return None;
        }
        if double {
            by_way!(self.0, factorise_double(equations))
        } else {
            by_way!(self.0, factorise(equations))
        }
    }

    /// Solve a block with its factors, which come back with the solution.
    pub(super) fn solve_with(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        right: &[Vector],
        factors: Factors,
    ) -> Option<Solved> {
        by_limbs!(
            derivative.limbs,
            self.correct(equations, derivative, right, factors)
        )
    }

    fn correct<const L: usize, const R: usize>(
        self,
        equations: &Equations<'_>,
        derivative: &Derivative,
        right: &[Vector],
        factors: Factors,
    ) -> Option<Solved> {
        by_way!(
            self.0,
            correct::<L, R>(equations, derivative, right, factors)
        )
    }

    /// Solve for `count` right-hand sides in every lane, `[row * count + k]`, whose rows
    /// were already multiplied by the scales.
    pub(super) fn substitute(self, factors: &Factors, right: &mut Vec<Eight>, count: usize) {
        assert_eq!(right.len(), factors.size * count);
        let mut x = Vec::with_capacity(right.len());
        for &row in &factors.order {
            x.extend_from_slice(&right[row * count..(row + 1) * count]);
        }
        by_way!(self.0, solve(factors, &mut x, &mut vec![], count));
        *right = x;
    }
}

impl Equations<'_> {
    fn index(&self, entry: usize, lane: usize) -> usize {
        entry * self.lanes + self.lane[lane]
    }

    /// Exponents of the largest entries of the rows.
    fn scales(&self) -> Option<Vec<i32>> {
        let (n, m) = (self.grid.len(), self.block.components.len());
        let size = (n - 1) * m;
        let derivative = &self.grid.derivative;
        let mut scales = Vec::with_capacity(size);
        for i in 1..n {
            let top = (1..n).map(|j| derivative.exponent(i * n + j)).max()?;
            scales.extend(std::iter::repeat_n(top, m));
            for &(row, _, entry) in &self.block.inside {
                let scale = &mut scales[(i - 1) * m + row];
                for lane in 0..LANES {
                    let exponent = self.samples[i - 1].real.exponent(self.index(entry, lane));
                    *scale = (*scale).max(exponent);
                }
            }
        }
        Some(scales)
    }
}

impl Factors {
    /// Rows `[row * count + k]` of the equations in the order of the factors.
    fn ordered(&self, rows: &[Eight], count: usize) -> Vec<Eight> {
        let mut all = Vec::with_capacity(rows.len());
        if !rows.is_empty() {
            for &row in &self.order {
                all.extend_from_slice(&rows[row * count..(row + 1) * count]);
            }
        }
        all
    }
}

/// A number over `2^shift` as the sum of two.
fn pair(words: &Words, index: usize, shift: i32) -> [f64; 2] {
    let value = words.binary64(index, shift);
    if value == 0.0 {
        return [0.0; 2];
    }
    let whole = words.float(index) >> shift;
    [value, (whole - value).to_f64()]
}

/// The sum and what its rounding misses.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let other = sum - a;
    (sum, (a - (sum - other)) + (b - other))
}

/// The kernels with the instructions of AVX-512.
#[cfg(target_arch = "x86_64")]
mod avx512 {
    use super::*;
    use crate::wide::avx512::*;
    include!("batch/kernel.rs");
}

/// The same with AVX2 and FMA.
#[cfg(target_arch = "x86_64")]
#[allow(unused_unsafe)]
mod avx2 {
    use super::*;
    use crate::wide::avx2::*;
    include!("batch/kernel.rs");
}

/// The same without special instructions.
#[allow(unused_unsafe)]
mod plain {
    use super::*;
    use crate::wide::plain::*;
    include!("batch/kernel.rs");
}

#[cfg(test)]
mod tests {
    use super::super::BlockPattern;
    use super::super::arithmetic::{dispatch, words_for};
    use super::super::grid::{Cell, Map, free_points};
    use super::super::solver::{
        Carried, Layout, Origin, PROBES, Problem, Solution, first_probes, solve, solve_together,
        weight,
    };
    use super::*;
    use crate::RunContext;
    use rug::{Complex, Float, Rational};

    /// A number of `bits` bits that is given by its place.
    fn number(bits: u32, a: usize, b: usize, c: usize) -> Float {
        let mut sum = Float::new(bits);
        for part in (0..bits as usize / 50 + 1).rev() {
            sum >>= 50;
            sum += weight(Origin::Sample, a, b, c, part);
        }
        sum
    }

    /// Blocks of 1, 3, 2 and 5 functions that differ in size by up to `2^spread`. The
    /// solutions of a cell in all lanes together, with the instructions of every processor,
    /// and one after the other.
    fn both(bits: u32, lanes: usize, spread: i32, complex: bool) -> [Vec<Solution>; 2] {
        let sizes = [1, 3, 2, 5];
        let dimension: usize = sizes.iter().sum();
        let mut entries = vec![];
        let mut start = 0;
        for size in sizes {
            for row in start..start + size {
                // All of the block, and some of those before it.
                let before = (0..start).filter(|column| (row + column) % 3 != 0);
                entries.extend(
                    before
                        .chain(start..start + size)
                        .map(|c| (row as u32, c as u32)),
                );
            }
            start += size;
        }
        let pattern = BlockPattern::new(dimension, entries.clone()).unwrap();
        let cell = Cell {
            from: Rational::new(),
            to: Rational::from(1),
            map: Map::Linear,
        };
        let mut nodes = vec![cell.from.clone()];
        nodes.extend(free_points(&cell, 14));
        let words = words_for(bits).unwrap();
        let grid = Grid::new(&cell, &nodes, words);
        // A function of size 2^s needs entries of size 2^(s_row - s_column).
        let size = |function: usize| -(function as i32 * 7 % 11) * spread / 10;
        let samples = (1..nodes.len())
            .map(|node| {
                let mut sample = SampleValues::new(entries.len(), lanes, bits).unwrap();
                for (entry, &(row, column)) in entries.iter().enumerate() {
                    for lane in 0..lanes {
                        let smooth = number(bits, entry, 0, 0)
                            + number(bits, entry, 1, 0) * &nodes[node]
                            + number(bits, entry, 2, lane) / 100u32;
                        let value = smooth << (size(row as usize) - size(column as usize));
                        if complex {
                            let value = Complex::with_val(bits, (&value, &value));
                            sample.set(entry, lane, &value).unwrap();
                        } else {
                            sample.set_real(entry, lane, &value).unwrap();
                        }
                    }
                }
                sample
            })
            .collect::<Vec<_>>();
        let samples = samples.iter().collect::<Vec<_>>();
        let first = (0..lanes)
            .map(|lane| {
                let value = |function: usize| {
                    let part = |p: usize| number(bits, 900 + p, function, lane) << size(function);
                    // The third lane has real values and the fourth none.
                    match lane {
                        2 => Complex::with_val(bits, part(0)),
                        3 => Complex::new(bits),
                        _ => Complex::with_val(bits, (part(0), part(1))),
                    }
                };
                (0..dimension).map(value).collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let carried = Carried {
            boundary: PROBES,
            sum: false,
        };
        let errors = vec![1e-30; dimension];
        let (none, slopes) = (vec![0.0; dimension], vec![1.0; nodes.len()]);
        let probes = first_probes(&errors, carried);
        let lost = [(); 2].map(|()| vec![0.0; dimension * PROBES]);
        let (layout, context) = (Layout::new(&pattern), RunContext::default());
        let problems = (0..lanes)
            .map(|lane| Problem {
                layout: &layout,
                grid: &grid,
                samples: &samples,
                slopes: &slopes,
                checks: &[],
                lane,
                lanes,
                start: &first[lane],
                inherited: &errors,
                earlier: &none,
                probes: &probes,
                lost: &lost,
                jumps: &[],
                carried,
                cell: 0,
                bits,
                sample_error: super::super::arithmetic::scaled(1.0, 1 - bits as i32),
                gaps: 1.0,
                own_factor: 1.0,
                growth_tested: false,
                long: false,
                context: &context,
            })
            .collect::<Vec<_>>();
        let together = |way| {
            let mut together = vec![];
            for problems in problems.chunks(LANES) {
                let batch = Batch(way);
                together.extend(dispatch!(words, solve_together(problems, batch)).unwrap());
            }
            together
        };
        // The factors with twice the digits, which only a way over a threshold uses.
        for block in &layout.blocks {
            let equations = Equations {
                block,
                grid: &grid,
                samples: &samples,
                lane: std::array::from_fn(|lane| lane % lanes),
                lanes,
                bits,
            };
            let size = (grid.len() - 1) * block.components.len();
            let one = Eight([1.0, -2.0, 0.3, 7.0, 0.0, 1e-9, -5.5, 3.1]);
            let solved = Way::all().into_iter().map(|way| {
                let derivative = Batch(way).derivative(&grid, bits)?;
                let factors = Batch(way).factors(&equations, &derivative, true)?;
                let mut x = vec![one; size * 2];
                Batch(way).substitute(&factors, &mut x, 2);
                Some(x)
            });
            let solved: Vec<_> = solved.collect();
            assert!(solved.iter().all(|other| *other == solved[0]));
            assert!(complex || bits > 300 || solved[0].is_some());
        }
        let mut all = Way::all().into_iter().map(together);
        let together: Vec<Solution> = all.next().expect("at least one way");
        for other in all {
            for (a, b) in together.iter().zip(&other) {
                for place in 0..a.defect.len() {
                    assert_eq!(a.values.get(place), b.values.get(place));
                }
                assert_eq!((&a.inherited, &a.defect), (&b.inherited, &b.defect));
            }
        }
        let alone = problems.iter();
        let alone = alone.map(|problem| dispatch!(words, solve(problem)).unwrap());
        [together, alone.collect()]
    }

    #[test]
    fn lanes_together_and_one_after_the_other_have_the_same_solution() {
        for (bits, lanes, spread) in [
            (60, 8, 0),
            (100, 8, 40),
            (145, 8, 0),
            (145, 5, 100),
            (145, 11, 300),
            (200, 1, 40),
            (300, 8, 40),
            // More than the batch does: left to the other way.
            (500, 8, 40),
        ] {
            let [together, alone] = both(bits, lanes, spread, false);
            assert_eq!(together.len(), lanes);
            for (lane, (a, b)) in together.iter().zip(&alone).enumerate() {
                let nodes = a.defect.len() / a.scale.len();
                for place in 0..a.defect.len() {
                    let scale = b.scale[place / nodes];
                    let (x, y) = (a.values.get(place), b.values.get(place));
                    if lane == 3 {
                        assert!(x.is_zero() && y.is_zero());
                        continue;
                    }
                    let error = Complex::with_val(bits, x - y).abs().real().to_f64() / scale;
                    let allowed = 2_f64.powi(12 - bits as i32);
                    assert!(error <= allowed, "{bits} {lanes} {spread} {lane}: {error}");
                    for (a, b) in [(&a.inherited, &b.inherited), (&a.defect, &b.defect)] {
                        let (a, b) = (a[place], b[place]);
                        assert!((a - b).abs() <= 1e-6 * b, "{bits} {lane}: {a} for {b}");
                    }
                }
            }
        }
    }

    #[test]
    fn complex_equations_are_left_to_the_other_way() {
        let [together, alone] = both(145, 8, 40, true);
        for (a, b) in together.iter().zip(&alone) {
            for place in 0..a.defect.len() {
                assert_eq!(a.values.get(place), b.values.get(place));
            }
            assert_eq!((&a.inherited, &a.defect), (&b.inherited, &b.defect));
        }
    }

    #[test]
    fn numbers_in_fixed_point_come_back() {
        for bits in [120, 190, 250] {
            let mut words = Words::new(words_for(bits).unwrap(), 2);
            for case in 0..200 {
                let value = number(bits, 7, case, 0) >> (case as u32 % 90);
                words.set(0, &value);
                let mut limbs = [0; 8];
                let place = 380 - 60;
                fixed(&words, 0, place, |limb, part| limbs[limb] = part, 8);
                // The highest limb with its sign.
                limbs[7] = ((limbs[7] << 12) as i64 >> 12) as u64;
                store(&limbs, place, &mut words, 1);
                let error = Float::with_val(64, words.float(1) - words.float(0)).abs();
                assert!(error <= Float::with_val(64, 1) >> place, "{bits} {case}");
            }
        }
    }
}
